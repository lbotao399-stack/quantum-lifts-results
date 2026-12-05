"""Integral full-source tests of the first pure middle coefficient at sparse native points."""
import argparse
from collections import defaultdict
from functools import lru_cache
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from incoming_matrix import FAMILIES, HERE, source
from integer_frame import COMMON_DENOMINATOR, FIRST, attached, first_fields, fit, groups, opened_graph, size, times, trace_values
from native_action import bracket, inner
from rational_image import native_data, resolved_terms
from third_image import trace_plans
from trace_image import label_array, plans


def families(bank, third):
    if third:
        return groups(bank["recipes"])
    by_key = defaultdict(list)
    for i, rec in enumerate(bank["recipes"]):
        if "arms" in rec:
            key = ("traces", rec["same_trace"], tuple(map(len, rec["arms"])), tuple(map(len, rec["spectators"])))
        else:
            key = ("graphs", json.dumps({k:v for k,v in rec.items() if k not in ("arm", "join", "marked_arms")}, sort_keys=True))
        by_key[key].append(i)
    return list(by_key.items())


def trace_test(matrix, native):
    return fit(times(native.reshape(52, 676), matrix.T.reshape(676, 1))).ravel()


def axis(t, matrix, arm):
    front = np.moveaxis(t, arm, 0)
    if int(abs(matrix).sum(axis=1).max()) * size(t) >= 2**61:
        result = times(matrix, front.reshape(26, -1))
    else:
        result = csr_matrix(matrix) @ front.reshape(26, -1)
    return np.moveaxis(result.reshape(front.shape), 0, arm)


def fused_terms(rule, x, third):
    out = defaultdict(lambda: np.zeros((26, 26), dtype=np.int64))
    for term, weight in rule.items():
        mark = term[-1]
        out[term[:-1]] += weight * (x[mark[0]] if third else bracket(x[mark[0]], x[mark[1]]))
    return out.items()


def graph_actions(recs, heights, x, native, base, rule, third, parity):
    first = recs[0]
    slots = tuple(first.get("slots", ()))
    mode = first.get("spectator", "") if third else first.get("product", "")
    halves, flags = attached(heights, first, x, base)
    accum = np.zeros((len(recs), 52), dtype=object)
    for columns, fixed_mark in fused_terms(rule, x, third):
        if third:
            native_mark = fixed_mark @ native - native @ fixed_mark
        for chosen, rest, phase in flags:
            selected = [x[columns[c][j]] for c,j in zip(slots, chosen)]
            labels = tuple(tuple(col[j] for j in ids) for col, ids in zip(columns, rest))
            left, right = halves(0, labels), halves(1, labels)
            factor = inner(selected[0].T, selected[1]) if mode == "gram" else 1
            if factor == 0:
                continue
            @lru_cache(maxsize=24)
            def direct(join, a):
                value = axis(left.transpose(join), fixed_mark.T, a)
                if mode == "bridge":
                    value = axis(value, selected[0].T, first["bridge_arm"])
                return value
            @lru_cache(maxsize=12)
            def exchanged(b):
                value = axis(right, fixed_mark, b)
                if mode == "bridge":
                    value = axis(value, selected[0], first["bridge_arm"])
                return value
            for j, rec in enumerate(recs):
                join = tuple(rec["join"])
                l = left.transpose(join)
                if third:
                    if mode not in ("", "gram"):
                        raise ValueError("Unexpected third-jet graph")
                    v = opened_graph(l, right, rec["arm"], native_mark)
                elif mode == "test":
                    arm = rec["arm"]
                    scalar = inner(fixed_mark.T, selected[0])
                    v = scalar * opened_graph(l, right, arm, native).astype(object)
                    v += parity * inner(l, axis(right, fixed_mark, arm)) * trace_test(selected[0], native).astype(object)
                elif mode in ("pair", "pair1", "pair2"):
                    ident = np.eye(26, dtype=np.int64)
                    a = selected[0] if selected else ident
                    b = selected[1] if len(selected) > 1 else ident
                    word = b @ fixed_mark @ a + parity * a @ fixed_mark @ b
                    v = inner(l, right) * trace_test(word, native).astype(object)
                elif mode in ("", "bridge", "gram"):
                    a, b = rec["marked_arms"]
                    v = opened_graph(direct(join, a), right, b, native).astype(object)
                    v += parity * opened_graph(l, exchanged(b), a, native).astype(object)
                else:
                    raise ValueError(("Unexpected exterior graph", mode))
                accum[j] += phase * factor * v.astype(object)
            direct.cache_clear()
            exchanged.cache_clear()
    halves.cache_clear()
    return fit(accum)


def run(name, folder, seeds, kind, begin, end, component=0):
    path = source(name, HERE / "data")
    raw = path.read_bytes()
    data = json.loads(gzip.decompress(raw))
    rule = resolved_terms(name)[component]
    if not rule:
        print(name, "identically zero in this middle component")
        return
    heights = tuple(data["heights"])
    third = name.startswith("third-")
    parity = data.get("exchange", 0)
    native, base = native_data()
    folder.mkdir(parents=True, exist_ok=True)
    resolution = ("original coefficient at Y23", "second pure middle component")[component]
    record = {"source_sha256": sha256(raw).hexdigest(), "rule": resolution,
              "first_seed": FIRST, "support": 8, "denominator": COMMON_DENOMINATOR}
    pin = folder / "inputs.json"
    if pin.exists() and json.loads(pin.read_bytes()) != record:
        raise ArithmeticError("Integral image checkpoint belongs to another source")
    if not pin.exists():
        temp = pin.with_suffix(f".{os.getpid()}.tmp")
        temp.write_text(json.dumps(record) + "\n")
        temp.replace(pin)
    label_data = label_array(heights, rule) if kind == "traces" and not third else None
    for g, (key, ids) in enumerate(families(data, third)):
        if key[0] != kind or not begin <= g < end:
            continue
        for part, at in enumerate(range(0, len(ids), 32 if kind == "traces" else len(ids))):
            chosen = ids[at:at + (32 if kind == "traces" else len(ids))]
            todo = []
            for seed in seeds:
                dest = folder / f"{g:04}-{part:03}-{seed}.npz"
                if dest.exists():
                    with np.load(dest, allow_pickle=False) as saved:
                        if saved["rows"].tolist() != chosen or saved["values"].shape != (len(chosen), 52):
                            raise ArithmeticError("Integral source checkpoint has wrong coordinates")
                else:
                    todo.append((seed, dest))
            if not todo:
                continue
            recs = [data["recipes"][i] for i in chosen]
            if kind == "traces":
                compiled = (trace_plans(recs, heights, (rule,)) if third
                            else plans(recs, parity, label_data))
            den = 1 if kind == "traces" else base[recs[0]["width"]][2]
            scale = COMMON_DENOMINATOR // den
            for seed, dest in todo:
                x = first_fields(seed)
                if kind == "traces":
                    v = fit(sum(trace_values(p, x, native).astype(object) for p in compiled))
                else:
                    v = graph_actions(recs, heights, x, native, base, rule, third, parity)
                if size(v)*scale >= 2**62:
                    raise OverflowError("Integral incoming numerator exceeds its archive")
                tmp = dest.with_suffix(f".{os.getpid()}.writing.npz")
                np.savez_compressed(tmp, rows=np.array(chosen), values=scale*v)
                tmp.replace(dest)
        if g % 25 == 0:
            print(name, kind, g, flush=True)
    print(name, kind, seeds[0], seeds[-1], "complete", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--family", choices=FAMILIES, required=True)
    ap.add_argument("--folder", type=Path, required=True)
    ap.add_argument("--kind", choices=("traces", "graphs"), required=True)
    ap.add_argument("--first", type=int, default=FIRST)
    ap.add_argument("--last", type=int, required=True)
    ap.add_argument("--begin", type=int, default=0)
    ap.add_argument("--end", type=int, default=10000)
    ap.add_argument("--component", choices=(0, 1), type=int, default=0)
    args = ap.parse_args()
    if args.last <= args.first:
        ap.error("The seed window must be nonempty")
    run(args.family, args.folder, range(args.first, args.last), args.kind, args.begin, args.end, args.component)
