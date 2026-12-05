"""Evaluate the published closed product in the complete incoming frame and test its image."""
import argparse
from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from incoming_matrix import FAMILIES, HERE, MIDDLE, P, SEEDS
from rational_image import fields_at, native_data
from determinant_image import matrix
from actual_integer import pairing, triples
from albert_scalar import historical_corners
from cubic_boundaries import alt_column, reduce
from substitution import act_middle

PRODUCT = HERE.parent / "f4_complete_source_20261124" / "closed_product_rational.json"


def coefficients():
    terms = json.loads(PRODUCT.read_bytes())["terms"]
    raw = {(2, 3): Counter(), (1, 2): Counter()}
    for t in terms:
        mark = tuple(t["marked_pair"])
        if mark in raw:
            key = (tuple(t["omitted_flavours"]), tuple(t["scalar_bilinear"]), (), t["marked_bilinear_last"])
            raw[mark][key] += t["coefficient"]
    first = raw[2, 3]
    second = Counter({key: 4 * v for key, v in raw[1, 2].items()})
    second.subtract(act_middle(first, 3, 1))
    second.subtract(act_middle(act_middle(first, 2, 1), 3, 2))
    return first, {key: v for key, v in second.items() if v}


@cache
def original_corners():
    return [(corner % P).astype(float) for corner in historical_corners()]


def scalar_values(fields, wanted, integral):
    if integral:
        _, bases = native_data()
        low, up, _ = bases[4]
        from scipy.sparse import csr_matrix
        operators = [csr_matrix(x) for x in fields]
        left = triples(low, [x.T.tocsr() for x in operators])
        right = triples(up.transpose(0, 2, 1, 3), operators)
        by_k = {k: triples(right[k], operators) for k in {w[2] for w in wanted}}
        return {w: pairing(left[w[0]], by_k[w[2]][w[1]]) for w in wanted}
    low, up = original_corners()
    x = (fields % P).astype(float)
    def alt(tensor, operators, omit):
        cols = [i for i in range(4) if i != omit]
        return ((-1)**omit * alt_column(tensor, operators[cols], (0, 1, 2), P)) % P
    left = np.stack([alt(low, x.transpose(0, 2, 1), n).ravel() for n in range(4)])
    right = {k: alt(up, x, k) for k in {w[2] for w in wanted}}
    values = {}
    for j, k in sorted({w[1:] for w in wanted}):
        value = reduce(left @ alt(right[k], x, j).ravel(), P)
        values.update({(i, j, k): int(v) for i, v in enumerate(value)})
    return values


def at_seed(seed, rules, integral):
    x = fields_at(seed)
    native, _ = native_data()
    grams = x.reshape(4, 676) @ x.transpose(0, 2, 1).reshape(4, 676).T
    opened = x.transpose(0, 2, 1).reshape(4, 676) @ native.reshape(52, 676).T
    needed = {u for rule in rules for u, g, _, k in rule}
    entries = scalar_values(x, {p for u in needed for p in permutations(u)}, integral)
    symmetric = {u: sum(entries[p] for p in permutations(u)) for u in needed}
    values = []
    for rule in rules:
        sums = [0] * 4
        for (u, g, _, k), c in rule.items():
            sums[k] += c * symmetric[u] * int(grams[g])
        values.append([sum(v * int(t) for v, t in zip(sums, col)) for col in opened.T])
    return values


def vector(integral):
    rules = coefficients()
    raw = np.array([at_seed(s, rules, integral) for s in SEEDS], dtype=object if integral else np.int64)
    tests = []
    for k, shape in enumerate(("4431", "4332")):
        data = json.loads(gzip.decompress((MIDDLE / f"middle-{shape}.json.gz").read_bytes()))
        tests.extend(int(v) for v in raw[:, k].ravel()[data["pivots"]])
    return tests if integral else [v % P for v in tests]


def certify(archives, ranks, values):
    rank = json.loads(ranks.read_bytes())
    blocks = []
    for f in FAMILIES:
        raw = gzip.decompress((archives / (f + ".u16.gz")).read_bytes())
        if sha256(raw).hexdigest() != rank["families"][f]["coordinates_sha256"]:
            raise ArithmeticError("The native image coordinates have changed")
        blocks.append(np.frombuffer(raw, dtype="<u2").reshape(-1, 3720))
    rows = np.concatenate(blocks)
    selected, cols = rank["rows"], rank["columns"]
    pivots = rows[selected]
    square = matrix(pivots[:, cols])
    if int(square.det()) != rank["minor"] or square.nrows() != 3016:
        raise ArithmeticError("The complete incoming minor failed")
    target = np.array([x % P for x in values], dtype=np.int64)
    weights = square.transpose().solve(matrix(target[cols, None]))
    weights = np.array(weights.entries(), dtype=np.int64)
    residual = (target - weights @ pivots) % P
    if np.any(residual[cols]):
        raise ArithmeticError("The selected native evaluations did not interpolate")
    extra = np.flatnonzero(residual)
    if not len(extra):
        return {"rank_mod_1009": len(cols), "product_in_modular_image": True}
    j = int(extra[0])
    relation = square.solve(matrix(pivots[:, j:j+1]))
    detector = np.zeros(3720, dtype=np.int64)
    detector[cols] = -np.array(relation.entries(), dtype=np.int64) % P
    detector[j] = 1
    value = int(target @ detector % P)
    if np.any(rows @ detector % P) or value != int(residual[j]):
        raise ArithmeticError("An original boundary or the product failed the separating test")
    det = int(matrix(np.vstack((pivots[:, cols+[j]], target[cols+[j]]))).det())
    if det != rank["minor"] * value % P:
        raise ArithmeticError("The augmented native minor failed")
    return {"rank_mod_1009": len(cols), "product_in_modular_image": False, "extra_column": j,
            "product_pairing": value, "augmented_minor": det, "annihilated_native_rows": len(rows),
            "detector": detector.tolist(), "product_values_mod_1009": target.tolist()}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="task", required=True)
    v = sub.add_parser("values")
    v.add_argument("--integral", action="store_true")
    v.add_argument("--write", type=Path, required=True)
    c = sub.add_parser("check")
    c.add_argument("--archives", type=Path, required=True)
    c.add_argument("--ranks", type=Path, required=True)
    c.add_argument("--modular", type=Path, required=True)
    c.add_argument("--integral", type=Path, required=True)
    c.add_argument("--write", type=Path)
    args = ap.parse_args()
    if args.task == "values":
        args.write.write_text(json.dumps(vector(args.integral), separators=(",", ":"))+"\n")
    else:
        integers = json.loads(args.integral.read_bytes())
        modular = json.loads(args.modular.read_bytes())
        if len(integers) != 3720 or [v % P for v in integers] != [v % P for v in modular]:
            raise ArithmeticError("The two original product evaluations disagree")
        result = certify(args.archives, args.ranks, integers)
        if args.write:
            args.write.write_text(json.dumps(result, separators=(",", ":"))+"\n")
        elif result != json.loads((HERE / "data" / "incoming-product.json").read_bytes()):
            raise ArithmeticError("The published product test changed")
        print({k:v for k,v in result.items() if k not in ("detector", "product_values_mod_1009")})
