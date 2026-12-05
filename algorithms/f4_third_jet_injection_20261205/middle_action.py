"""Evaluate every coupled middle representative and Q0 on a common integral assignment."""
import argparse
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import prod
from pathlib import Path
import random

import numpy as np
from scipy.sparse import csr_matrix

from coupling import highest
from native_action import inner, magnitude
from literal_graphs import flags_with_holes
from literal_traces import ForwardWords, exact_dots, exact_sum, source_plan
from verify import ADJOINT
from verify_action import components
from verify_native import sign

HERE = Path(__file__).resolve().parent
SEED = 202612053720
PAIRS = tuple(combinations(range(4), 2))


def assignment(native):
    rng = random.Random(SEED)
    coords = np.zeros((10, 52), dtype=np.int64)
    for row in coords:
        for j in rng.sample(range(52), 16):
            row[j] = rng.choice((-1, 1))
    fields = (coords @ native.reshape(52, 676)).reshape(10, 26, 26)
    direct = [fields[i] @ fields[j] - fields[j] @ fields[i] for i, j in PAIRS]
    raw = ADJOINT.read_bytes()
    if sha256(raw).hexdigest() != "73891f9975628604fa96c5049cb56f9cb77252f8e68bd48e8f60692f89b012e6":
        raise ValueError("Native adjoint pin changed")
    constants = np.zeros((52, 52, 52), dtype=np.int64)
    for i, entries in enumerate(json.loads(gzip.decompress(raw))["scientific"]["matrices"]):
        for out, inp, num, den in entries:
            if den != 1:
                raise ArithmeticError("Nonintegral native bracket")
            constants[i, out, inp] = num
    brackets = [(coords[i] @ constants.reshape(52, -1)).reshape(52, 52) @ coords[j] for i, j in PAIRS]
    independent = (np.asarray(brackets) @ native.reshape(52, 676)).reshape(6, 26, 26)
    if not np.array_equal(direct, independent):
        raise ArithmeticError("Independent native brackets disagree")
    return fields[:4], [fields[4:], independent]


def trace_flags(rule):
    assignments, signs = [], []
    for coefficient, mark, columns in rule["terms"]:
        for permuted in product(*(permutations(c) for c in columns)):
            assignments.append(sum(permuted, ()) + tuple(mark))
            signs.append(coefficient * prod(sign(p) for p in permuted))
    return np.array(assignments, dtype=np.uint32).T, np.array(signs, dtype=np.int64)


def trace_values(recipes, flags, fields, marks):
    degree = len(flags[0]) - 2
    plan = source_plan([[(degree, degree+1), *rec["traces"]] for rec in recipes], *flags)
    matrix, pairs, opened, destinations, closed, factors, _ = plan
    words = ForwardWords(closed, opened)
    tables = words.halves(fields)
    scalars = np.zeros(len(closed), dtype=object)
    for ids, n, m, left, right in words.splits[0]:
        for at in range(0, len(ids), 192):
            take = slice(at, at+192)
            scalars[ids[take]] = exact_dots(tables[n][left[take]], tables[m][right[take]])
    spectators = np.ones(len(destinations), dtype=object)
    for factor in factors:
        spectators *= scalars[factor]
    values = np.zeros((2, len(opened)), dtype=object)
    for ids, n, m, left, right in words.splits[1]:
        for at in range(0, len(ids), 192):
            take = slice(at, at+192)
            target = ids[take]
            a, b = tables[n][left[take]], tables[m][right[take]]
            for row, directions in zip(values, marks):
                chosen = directions[pairs[target]].astype(np.float64)
                if 26 * magnitude(chosen) * magnitude(a) >= 2**53:
                    raise ArithmeticError("Integral marked trace exceeds exact binary64")
                row[target] = exact_dots(chosen @ a, b)
    return [[Fraction(v) for v in exact_sum(matrix, spectators * row[destinations])]
            for row in values]


def sparse_axis(tensor, operator, norm, arm):
    if norm * magnitude(tensor) >= 2**61:
        raise ArithmeticError("Integral graph action exceeds its accumulator")
    moved = np.moveaxis(tensor, arm, 0)
    changed = (operator @ moved.reshape(26, -1)).reshape(moved.shape)
    return np.moveaxis(changed, 0, arm)


def side(tensor, pattern, matrices, norms, labels):
    for column, arms in pattern:
        level = {(): tensor}
        for depth, arm in enumerate(arms):
            higher = {}
            for subset in combinations(labels[column], depth+1):
                terms = [sparse_axis(level[subset[:k]+subset[k+1:]], matrices[i], norms[i], arm)
                         for k, i in enumerate(subset)]
                if sum(magnitude(x) for x in terms) >= 2**61:
                    raise ArithmeticError("Integral signed column exceeds its accumulator")
                higher[subset] = sum((-1)**(depth-k)*v for k, v in enumerate(terms))
            level = higher
        if arms:
            tensor = level[tuple(labels[column])]
    return tensor


def graph_values(recipes, rule, fields, marks, base):
    rec = recipes[0]
    mode = rec.get("spectator", "")
    if "exchange" in rec or mode not in ("", "gram", "gram_test", "test1", "test2", "bridge"):
        raise ValueError("Unsupported middle-basis contraction")
    lower, upper, denominator = base[rec["width"]]
    operators = [[csr_matrix(a) for a in block] for block in (fields.transpose(0, 2, 1), fields)]
    norms = [[int(abs(a).sum(axis=1).max()) for a in block] for block in operators]
    marked = [[csr_matrix(a) for a in block] for block in marks]
    mark_norms = [[int(abs(a).sum(axis=1).max()) for a in block] for block in marked]
    # Bound the number of live integral four-arm tensors independently of the number of flavour terms.
    @lru_cache(maxsize=8)
    def half(index, labels):
        pattern = rec[("left", "right")[index]]
        return side((lower, upper)[index], pattern, operators[index], norms[index], dict(labels))

    slots = tuple(rec.get("slots", ()))
    heights = tuple(len(col) for col in rule["terms"][0][2])
    flags = flags_with_holes(heights, slots)
    result = [[0 for _ in recipes] for _ in marks]
    for coeff, pair, columns in rule["terms"]:
        p = PAIRS.index(tuple(pair))
        for fixed, remaining, phase in flags:
            labels = [tuple(column[i] for i in picks) for column, picks in zip(columns, remaining)]
            both = [half(i, tuple((col, labels[col]) for col, axes in rec[name] if axes))
                    for i, name in enumerate(("left", "right"))]
            low, up = both
            selected = [columns[col][j] for col, j in zip(slots, fixed)]
            gram = inner(fields[selected[0]].T, fields[selected[1]]) if mode in ("gram", "gram_test") else 1
            if mode == "bridge":
                i = selected[0]
                low = sparse_axis(low, operators[0][i], norms[0][i], rec["bridge_arm"])
            multiplier = int(phase) * coeff * gram
            for j, recipe in enumerate(recipes):
                front = low.transpose(recipe["join"])
                if mode in ("test1", "test2", "gram_test"):
                    word = fields[selected[-1] if mode == "gram_test" else selected[0]]
                    if mode == "test2":
                        word = word @ fields[selected[1]]
                    factor = multiplier * inner(front, up)
                    for axis, row in enumerate(result):
                        row[j] += factor * inner(marks[axis][p].T, word)
                else:
                    for axis, row in enumerate(result):
                        v = sparse_axis(up, marked[axis][p], mark_norms[axis][p], recipe["arm"])
                        row[j] += multiplier * inner(front, v)
    half.cache_clear()
    return [[Fraction(v, denominator) for v in row] for row in result]


def run(packet_path, kind, checkpoint):
    raw = packet_path.read_bytes()
    data = json.loads(gzip.decompress(raw))
    shape = tuple(map(int, data["shape"]))
    rule = highest(shape, 2)
    native, base = components()
    fields, marks = assignment(native)
    flags = trace_flags(rule) if kind == "traces" else None
    groups = defaultdict(list)
    for i, rec in enumerate(data["recipes"]):
        if kind == "traces" and "traces" in rec:
            tail, spectators = rec["traces"]
            groups[(len(tail), tuple(map(len, spectators)))].append(i)
        elif kind == "graphs" and "traces" not in rec:
            key = {k: v for k, v in rec.items() if k not in ("join", "arm")}
            groups[json.dumps(key, sort_keys=True)].append(i)
    batches = []
    for group in groups.values():
        size = 24 if kind == "traces" else len(group)
        batches.extend(group[i:i+size] for i in range(0, len(group), size))
    pin = {"packet_sha256": sha256(raw).hexdigest(), "kind": kind, "seed": SEED, "shape": data["shape"]}
    saved = json.loads(checkpoint.read_bytes()) if checkpoint.exists() else {**pin, "groups": 0, "entries": {}}
    if any(saved[k] != v for k, v in pin.items()):
        raise ValueError("Middle action checkpoint uses different inputs")
    for n, group in enumerate(batches[saved["groups"]:], saved["groups"]):
        recipes = [data["recipes"][i] for i in group]
        values = (trace_values(recipes, flags, fields, marks) if kind == "traces"
                  else graph_values(recipes, rule, fields, marks, base))
        for i, src, img in zip(group, *values, strict=True):
            saved["entries"][str(i)] = [str(src), str(img)]
        saved["groups"] = n+1
        temporary = checkpoint.with_suffix(".tmp")
        temporary.write_text(json.dumps(saved, separators=(",", ":")) + "\n")
        temporary.replace(checkpoint)
        if (n+1) % 15 == 0:
            print(kind, n+1, len(batches), len(saved["entries"]), flush=True)
    print(kind, len(saved["entries"]), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--packet", type=Path, required=True)
    ap.add_argument("--kind", choices=("traces", "graphs"), required=True)
    ap.add_argument("--checkpoint", type=Path, required=True)
    args = ap.parse_args()
    run(args.packet, args.kind, args.checkpoint)
