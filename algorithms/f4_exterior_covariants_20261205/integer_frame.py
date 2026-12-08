"""Integral first-component middle evaluations for the registered rational separating test."""
import argparse
from collections import defaultdict
from functools import cache, lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import os
import random

import numpy as np
from scipy.sparse import csr_matrix

from incoming_matrix import MIDDLE
from rational_image import native_data
from covariants import TraceGroup
from literal_graphs import flags_with_holes
from middle_action import side
from native_action import inner

FIRST = 20261208500
COMMON_DENOMINATOR = 81


def size(a):
    return max(abs(int(a.min(initial=0))), abs(int(a.max(initial=0))))


def times(a, b):
    """Integral batched products, with an exact bound on every signed partial sum."""
    n = a.shape[-1]
    aa, bb = size(a), size(b)
    bound = n * aa * bb
    if bound < 2**53:
        return (a.astype(np.float64, copy=False) @ b.astype(np.float64, copy=False)).astype(np.int64)
    if bound >= 2**62:
        return a.astype(object) @ b.astype(object)
    if aa > bb:
        return times(b.swapaxes(-1, -2), a.swapaxes(-1, -2)).swapaxes(-1, -2)
    base = max(2, min(32768, (2**51 - 1) // max(1, n * aa)))
    if base <= 2:
        return a.astype(np.int64) @ b.astype(np.int64)
    # Truncation toward zero keeps both digits of each entry of the same sign.
    upper = np.where(b >= 0, b // base, -((-b) // base))
    digit = b - upper * base
    return times(a, digit) + base * times(a, upper)


def fit(a):
    if size(a) >= 2**62:
        raise OverflowError("An exact sparse-frame coordinate exceeds its signed archive")
    return a.astype(np.int64, copy=False)


@cache
def first_fields(seed):
    native, _ = native_data()
    rng = random.Random(seed)
    points = []
    for _ in range(4):
        chosen = rng.sample(range(52), 8)
        points.append(sum(rng.choice((-1, 1)) * native[i] for i in chosen))
    return np.stack(points)


def words(plan, fields, opened, native):
    table = {1: fields[plan.halves[1] & 3]}
    for n in range(2, max(plan.halves) + 1):
        vals = np.empty((len(plan.halves[n]), 26, 26), dtype=np.int64)
        for i, (ids, parents) in enumerate(plan.steps[n]):
            if len(ids):
                vals[ids] = fit(times(table[n-1][parents], fields[i]))
        table[n] = vals
    vals = np.empty((len(plan.words), 52) if opened else len(plan.words), dtype=np.int64)
    def contract(t):
        return fit(times(t.swapaxes(-1, -2).reshape(-1, 676), native.reshape(52, 676).T)) if opened else t.trace(axis1=1, axis2=2)
    if hasattr(plan, "single"):
        vals[plan.single] = contract(fields[plan.words[plan.single] & 3])
    for ids, n, m, li, ri in plan.split:
        for i in range(0, len(ids), 128):
            block = slice(i, i+128)
            vals[ids[block]] = contract(times(table[n][li[block]], table[m][ri[block]]))
    return vals


def trace_values(plan, x, native):
    n = plan.matrix.shape[0]
    if plan.empty:
        return np.zeros((n, 52), dtype=np.int64)
    opened = words(plan.opened, x, True, native)
    factors = np.ones(len(plan.tail_ids), dtype=np.int64)
    if plan.closed:
        scalars = words(plan.closed, x, False, native)
        for ids in plan.factor_ids:
            if size(factors) * size(scalars) >= 2**62:
                factors = factors.astype(object)
            factors = factors * scalars[ids]
    bound = int(abs(plan.matrix).sum(axis=1).max()) * size(factors) * size(opened)
    if bound < 2**62:
        return plan.matrix @ (opened[plan.tail_ids] * factors.astype(np.int64)[:, None])
    data = opened[plan.tail_ids].astype(object) * factors[:, None]
    result = []
    for j in range(n):
        row = plan.matrix.getrow(j)
        result.append(row.data.astype(object) @ data[row.indices])
    return fit(np.asarray(result, dtype=object))


def attached(heights, rec, x, base):
    lower, upper, _ = base[rec["width"]]
    slots = tuple(rec.get("slots", ()))
    mats = tuple(csr_matrix(t) for t in x)
    operators = (tuple(t.T.tocsr() for t in mats), mats)
    norms = [tuple(int(abs(t).sum(axis=1).max()) for t in group) for group in operators]
    @lru_cache(maxsize=32)
    def half(which, labels):
        return side((lower, upper)[which], rec[("left", "right")[which]],
                    operators[which], norms[which], labels)
    return half, flags_with_holes(heights, slots)


def opened_graph(left, right, arm, native):
    a = np.moveaxis(left, arm, 0).reshape(26, -1)
    b = np.moveaxis(right, arm, 0).reshape(26, -1)
    return fit(times(native.reshape(52, 676), times(a, b.T).reshape(676, 1))).ravel()


def middle_graphs(recs, heights, x, native, base):
    rec = recs[0]
    half, flags = attached(heights, rec, x, base)
    parts = np.zeros((len(recs), 52), dtype=object)
    mode = rec.get("spectator", "")
    for fixed, rest, phase in flags:
        rest = tuple(map(tuple, rest))
        left, right = half(0, rest), half(1, rest)
        gram = inner(x[fixed[0]].T, x[fixed[1]]) if mode in ("gram", "gram_test") else 1
        for j, r in enumerate(recs):
            lower = left.transpose(r["join"])
            if mode in ("gram_test", "test1"):
                marked = times(native.reshape(52, 676), x[fixed[-1]].T.reshape(-1, 1)).ravel()
                parts[j] += phase * gram * inner(lower, right) * marked.astype(object)
            elif mode in ("", "gram"):
                parts[j] += phase * gram * opened_graph(lower, right, r["arm"], native).astype(object)
            else:
                raise ValueError("Unexpected spectator in the selected middle basis")
    half.cache_clear()
    return fit(parts)


def groups(recipes):
    result = defaultdict(list)
    for i, r in enumerate(recipes):
        if "traces" in r:
            tail, spectators = r["traces"]
            key = ("traces", len(tail), tuple(map(len, spectators)))
        else:
            key = ("graphs", json.dumps({k:v for k,v in r.items() if k not in ("join", "arm")}, sort_keys=True))
        result[key].append(i)
    return list(result.items())


def build(folder, first, last, begin, end, kind, shape="4431"):
    packet = MIDDLE / f"middle-{shape}.json.gz"
    raw = packet.read_bytes()
    bank = json.loads(gzip.decompress(raw))
    native, base = native_data()
    heights = tuple(bank["heights"])
    folder.mkdir(parents=True, exist_ok=True)
    expected = {"middle_packet": sha256(raw).hexdigest(), "first": FIRST, "support": 8,
                "denominator": COMMON_DENOMINATOR, "middle_factor": 4}
    pin = folder / "inputs.json"
    if pin.exists() and json.loads(pin.read_bytes()) != expected:
        raise ArithmeticError("The integral frame checkpoint belongs to another test")
    if not pin.exists():
        temp = pin.with_suffix(f".{os.getpid()}.tmp")
        temp.write_text(json.dumps(expected) + "\n")
        temp.replace(pin)
    for g, (key, ids) in enumerate(groups(bank["recipes"])):
        if key[0] != kind or not begin <= g < end:
            continue
        recs = [bank["recipes"][i] for i in ids]
        p = TraceGroup([r["traces"] for r in recs], heights) if kind == "traces" else None
        denominator = 1 if p is not None else base[recs[0]["width"]][2]
        scale = 4 * COMMON_DENOMINATOR // denominator
        for seed in range(first, last):
            path = folder / f"{g:04}-{seed}.npz"
            if path.exists():
                with np.load(path, allow_pickle=False) as stored:
                    if stored["rows"].tolist() != ids or stored["values"].shape != (len(ids), 52):
                        raise ArithmeticError("Mismatched integral frame checkpoint")
                continue
            x = first_fields(seed)
            v = trace_values(p, x, native) if p is not None else middle_graphs(recs, heights, x, native, base)
            if size(v) * scale >= 2**62:
                raise OverflowError("Scaled exact middle numerator would overflow")
            dest = path.with_suffix(f".{os.getpid()}.writing.npz")
            np.savez_compressed(dest, rows=np.array(ids), values=scale * v)
            dest.replace(path)
        if g % 10 == 0:
            print(kind, g, first, last, flush=True)


if __name__ == "__main__":
    options = argparse.ArgumentParser(description=__doc__)
    options.add_argument("--folder", type=Path, required=True)
    options.add_argument("--first", type=int, required=True)
    options.add_argument("--last", type=int, required=True)
    options.add_argument("--begin", type=int, default=0)
    options.add_argument("--end", type=int, default=10000)
    options.add_argument("--kind", choices=("traces", "graphs"), required=True)
    options.add_argument("--shape", choices=("4431", "4332"), default="4431")
    args = options.parse_args()
    build(args.folder, args.first, args.last, args.begin, args.end, args.kind, args.shape)
