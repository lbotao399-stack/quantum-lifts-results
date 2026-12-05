"""Reconstruct the native covariant evaluation rows in forward trace and tensor order."""
import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
from itertools import permutations, product
import json
from math import prod
from pathlib import Path
import random
import sys

import numpy as np
from flint import nmod_mat
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
SCALAR = HERE.parent / "f4_scalar_product_fate_20261205"
sys.path[:0] = [str(SCALAR / "degree13"), str(SCALAR)]
from literal_traces import ForwardWords, sample, source_plan
from literal_graphs import flags_with_holes
from verify_native import inputs, sign

P = 1009


def flag_table(heights):
    flags = list(product(*(permutations(range(h)) for h in heights)))
    labels = np.array([sum(f, ()) + (0, 1) for f in flags], dtype=np.uint32).T
    signs = np.array([prod(sign(c) for c in f) for f in flags], dtype=np.int64)
    return labels, signs


def field(seed, native):
    rng = random.Random(seed)
    return np.stack([sum(rng.randrange(-3, 4) * m for m in native) for _ in range(4)])


def columns(tensor, pattern, fields, remaining):
    # Enumerate the ordered column permutations. Each intermediate is an exact residue.
    value = tensor
    for col, axes in pattern:
        if not axes:
            continue
        out = np.zeros_like(value)
        def append(node, order, left):
            if not left:
                np.add(out, sign(order) * node, out=out)
                return
            axis = axes[len(order)]
            front = np.moveaxis(node, axis, 0)
            for j in left:
                entry = (fields[j] @ front.reshape(26, -1)).reshape(front.shape)
                v = entry - P * np.floor(entry / P)
                append(np.moveaxis(v, 0, axis), order + (j,), tuple(k for k in left if k != j))
        append(value, (), remaining[col])
        value = out - P * np.floor(out / P)
    return value


def verify_graph_group(records, first, native, base, heights, exchange):
    spec = records[0]
    width = spec["width"]
    lower, upper = base[width]
    mode = spec.get("spectator", "")
    slots = tuple(spec.get("slots", ()))
    flags = flags_with_holes(tuple(heights), slots) if slots else [
        ((), tuple(tuple(range(n)) for n in heights), 1)]
    xs = [(m.astype(float) % P) for m in first]
    duals = [m.T.copy() for m in xs]
    total = np.zeros((len(records), 52), dtype=np.int64)
    left_parts, right_parts = {}, {}
    for fixed, rest, phase in flags:
        lk = tuple(rest[col] for col, axes in spec["left"] if axes)
        rk = tuple(rest[col] for col, axes in spec["right"] if axes)
        if lk not in left_parts:
            left_parts[lk] = columns(lower, spec["left"], duals, rest)
        if rk not in right_parts:
            right_parts[rk] = columns(upper, spec["right"], xs, rest)
        l, r = left_parts[lk], right_parts[rk]
        if mode == "bridge":
            arm = spec["bridge_arm"]
            moved = np.moveaxis(l, arm, 0)
            added = duals[fixed[0]] @ moved.reshape(26, -1)
            l = np.moveaxis((added % P).reshape(moved.shape), 0, arm)
        if "exchange" in spec:
            u, v = spec["exchange"]
            axes = [u, v, *(i for i in range(width) if i not in (u, v))]
            changed = exchange @ r.transpose(axes).reshape(676, -1)
            r = (changed % P).reshape((26,) * 4).transpose(np.argsort(axes))
        factor = 1
        if mode == "gram":
            i, j = fixed
            factor = int(np.trace(xs[i] @ xs[j])) % P
        elif mode in ("test1", "test2", "gram_test"):
            word = first[fixed[-1] if mode == "gram_test" else fixed[0]]
            if mode == "gram_test":
                factor = int(np.trace(xs[fixed[0]] @ xs[fixed[1]])) % P
            if mode == "test2":
                word = word @ first[fixed[1]]
            test = np.asarray(native @ word.T.ravel()) % P
        for i, recipe in enumerate(records):
            a = l.transpose(recipe["join"])
            if mode in ("test1", "test2", "gram_test"):
                entry = factor * (int(np.sum(a * r)) % P) * test
            else:
                arm = recipe["arm"]
                b = np.moveaxis(r, arm, 0).reshape(26, -1)
                a = np.moveaxis(a, arm, 0).reshape(26, -1)
                # Contract the two tensors first; then evaluate every native colour.
                dual = np.einsum("jm,im->ij", b, a).astype(np.int64) % P
                entry = factor * np.asarray(native @ dual.ravel())
            total[i] += phase * entry
    return total % P


def run(packet, kind, checkpoint):
    raw = packet.read_bytes()
    data = json.loads(gzip.decompress(raw))
    native, base = inputs()
    sparse = csr_matrix(native.reshape(52, 676))
    base = {w: (lo.astype(float), up.astype(float)) for w, (lo, up) in base.items()}
    heights = data["heights"]
    inputs_by_seed = [field(s, native) for s in data["seeds"]]
    expected = np.array(data["rows"], dtype=np.uint16)
    n = len(data["recipes"])
    if expected.shape != (n, 52 * len(inputs_by_seed)) or len(set(data["pivots"])) != n:
        raise ArithmeticError("Incomplete native evaluation frame")
    selected = expected[:, data["pivots"]]
    det = int(nmod_mat(selected.tolist(), P).det())
    if not det or det != data["determinant"]:
        raise ArithmeticError("The original native minor failed")
    groups = defaultdict(list)
    for i, recipe in enumerate(data["recipes"]):
        if kind == "traces" and "traces" in recipe:
            tail, spectators = recipe["traces"]
            groups[(len(tail), tuple(map(len, spectators)))].append(i)
        elif kind == "graphs" and "traces" not in recipe:
            key = {k: v for k, v in recipe.items() if k not in ("join", "arm")}
            groups[json.dumps(key, sort_keys=True)].append(i)
    pin = {"packet_sha256": sha256(raw).hexdigest(), "kind": kind, "determinant": det}
    saved = json.loads(checkpoint.read_bytes()) if checkpoint.exists() else {**pin, "groups": 0, "entries": 0, "rows": 0}
    if any(saved[k] != v for k, v in pin.items()):
        raise ValueError("Checkpoint belongs to another native source bank")
    labels, signs = flag_table(heights)
    degree = sum(heights)
    exchange = None
    if any("exchange" in rec for rec in data["recipes"]):
        info = json.loads((HERE.parent / "f4_native_checkpoint_20261204/albert_bank/input-verification.json").read_bytes())
        inv = np.zeros((26, 26), dtype=np.int64)
        for i, j, num, den in info["inverse_metric"]:
            inv[i, j] = num * pow(den, -1, P) % P
        low = base[4][0].astype(np.int64).transpose(0, 2, 1, 3)
        ex = np.einsum("ai,ijkl->ajkl", inv, low) % P
        ex = np.einsum("bj,ajkl->abkl", inv, ex) % P
        exchange = csr_matrix(ex.reshape(676, 676))
    for group, ids in enumerate(groups.values()):
        if group < saved["groups"]:
            continue
        recipes = [data["recipes"][i] for i in ids]
        if kind == "traces":
            # The two fixed labels 0,1 select a single independent test-variable slot.
            plan = source_plan([[(degree, degree + 1), *r["traces"]] for r in recipes], labels, signs)
            words = ForwardWords(plan[4], plan[2])
        for j, first in enumerate(inputs_by_seed):
            if kind == "traces":
                _, values = sample(plan, words, first, sparse, True, False)
                values = values[:, :52]
            else:
                values = verify_graph_group(recipes, first, sparse, base, heights, exchange)
            if not np.array_equal(values, expected[ids, 52*j:52*(j+1)]):
                raise ArithmeticError(("Native covariant coefficient mismatch", kind, group, j))
        saved["entries"] += len(ids) * expected.shape[1]
        saved["rows"] += len(ids)
        saved["groups"] = group + 1
        tmp = checkpoint.with_suffix(".tmp")
        tmp.write_text(json.dumps(saved, indent=2) + "\n")
        tmp.replace(checkpoint)
        if (group + 1) % 10 == 0:
            print(kind, group + 1, len(groups), saved["rows"], flush=True)
    return saved


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet", type=Path, required=True)
    parser.add_argument("--kind", choices=("traces", "graphs"), required=True)
    parser.add_argument("--checkpoint", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(run(args.packet, args.kind, args.checkpoint)))
