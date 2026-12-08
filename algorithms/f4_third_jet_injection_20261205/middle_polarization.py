"""Recover the six marked coefficients of each source from ordinary flavour substitutions."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
import gzip
from itertools import combinations, permutations, product
import json
from math import prod
from pathlib import Path

import numpy as np
from flint import fmpz_mat, nmod_mat
from scipy.sparse import csr_matrix

from coupling import highest
from covariants import P, TraceGroup, corners, graph_rows, spectator_block, tensor_columns
from middle_action import HERE, PAIRS, assignment, components


def tuple_matrix(matrix):
    return tuple(tuple(map(int, row)) for row in matrix)


def substitutions(shape):
    identity = np.eye(4, dtype=int)
    # The first three flavour weights of the coupled source are equal to four.
    # Permuting these labels changes only the orientation of the marked pair.
    canonical = {(1, 2): [(Fraction(1), identity)]} if shape == "4332" else {(2, 3): [(Fraction(4), identity)]}
    if shape == "4431":
        terms = []
        for t, numerator in ((1, 8), (-1, -8), (2, -1), (-2, 1)):
            a = identity.copy()
            a[1, 3] = t
            b = identity.copy()
            b[2, 3] = t
            mixed = b.copy()
            mixed[1] += b[2]
            weight = Fraction(numerator, 12)
            terms.extend([(weight, a), (weight, mixed), (-weight, b)])
        canonical[1, 2] = terms
    by_pair = {}
    for pair in PAIRS:
        original = (2, 3) if 3 in pair else (1, 2)
        by_pair[pair] = Counter()
        if original not in canonical:
            continue
        for order in permutations(range(3)):
            perm = list(order) + [3]
            oriented = tuple(perm[i] for i in original)
            if tuple(sorted(oriented)) == pair:
                relabel = identity[perm]
                sign = 1 if oriented == pair else -1
                for factor, transform in canonical[original]:
                    by_pair[pair][tuple_matrix(transform @ relabel)] += sign * factor
                break
    return by_pair


@cache
def exterior_columns(transform, height):
    # Coefficients of the alternating column after a literal flavour substitution.
    output = []
    for ids in combinations(range(4), height):
        square = fmpz_mat([[transform[i][j] for j in ids] for i in range(height)])
        det = int(square.det())
        if det:
            output.append((ids, det))
    return output


def check_identity(shape, rules):
    rule = highest(tuple(map(int, shape)), 2)
    top = [sum(int(v)>i for v in shape) for i in range(int(shape[0]))]
    for pair in PAIRS:
        expected = {tuple(map(tuple, cols)): c for c, p, cols in rule["terms"] if tuple(p) == pair}
        found = Counter()
        for transform, factor in rules[pair].items():
            for terms in product(*(exterior_columns(transform, h) for h in top)):
                found[tuple(col for col, _ in terms)] += factor * prod(v for _, v in terms)
        if {k: v for k, v in found.items() if v} != expected:
            raise ArithmeticError(("Flavour polarization fails over the rationals", shape, pair))
    return rule


def native_tests(shape, direct):
    rules = substitutions(shape)
    check_identity(shape, rules)
    fields, tests = assignment(direct)
    flat = direct.reshape(52, -1)
    # Select the original coordinate columns independently over the working field.
    reduced, rank = nmod_mat(flat.tolist(), P).rref()
    if rank != 52:
        raise ArithmeticError("Native colour frame is singular")
    columns = [next(j for j in range(reduced.ncols()) if reduced[i,j]) for i in range(rank)]
    square = nmod_mat(flat[:, columns].tolist(), P)
    coefficients = []
    for sample in tests:
        actual = nmod_mat((sample.reshape(6, -1)[:, columns] % P).tolist(), P) * square.inv()
        coords = np.asarray(actual.tolist(), dtype=np.int64)
        if not np.array_equal((coords @ flat) % P, sample.reshape(6, -1) % P):
            raise ArithmeticError("The independent jet coordinates do not reconstruct")
        coefficients.append(coords)
    by_field = defaultdict(lambda: np.zeros((52, 2), dtype=np.int64))
    for p, pair in enumerate(PAIRS):
        for matrix, weight in rules[pair].items():
            residue = weight.numerator * pow(weight.denominator, -1, P) % P
            by_field[matrix] += residue * np.stack([v[p] for v in coefficients], axis=1)
    return [(((np.asarray(t) @ fields.reshape(4,-1)).reshape(4,26,26) % P).astype(float), weights % P)
            for t, weights in by_field.items() if np.any(weights % P)]


def evaluate_groups(data, kind, native, directions):
    sparse = csr_matrix(native.reshape(52, 676))
    heights = tuple(data["heights"])
    groups = defaultdict(list)
    for i, rec in enumerate(data["recipes"]):
        if kind == "traces" and "traces" in rec:
            tail, spectators = rec["traces"]
            groups[(len(tail), tuple(map(len, spectators)))].append(i)
        elif kind == "graphs" and "traces" not in rec:
            groups[json.dumps({k: v for k, v in rec.items() if k not in ("join", "arm")}, sort_keys=True)].append(i)
    bases = {width: corners(width, P)[:2] for width in (3, 4)} if kind == "graphs" else {}
    for group in groups.values():
        recipes = [data["recipes"][i] for i in group]
        spec = recipes[0]
        if kind == "traces":
            plan = TraceGroup([r["traces"] for r in recipes], heights)
        else:
            width = spec["width"]
            lower, upper = bases[width]
            joins = [(0,1,2)] if width == 3 else [(0,1,2,3), (0,2,1,3), (0,2,3,1)]
            count_arms = "arm" in spec
            ids = [joins.index(tuple(r["join"])) * (width if count_arms else 1) + r.get("arm", 0) for r in recipes]
        combined = np.zeros((len(group),2), dtype=np.int64)
        for fields, tests in directions:
            if kind == "traces":
                colours = plan.evaluate(fields, sparse)
            elif "spectator" in spec:
                values = spectator_block(heights, spec["left"], spec["right"], spec["spectator"], spec["slots"],
                                         lower, upper, fields, sparse, spec.get("bridge_arm"))
                colours = values[ids]
            else:
                l = tensor_columns(lower, spec["left"], fields.transpose(0,2,1))
                r = tensor_columns(upper, spec["right"], fields)
                colours = graph_rows(l, r, width, sparse)[ids]
            combined += colours @ tests
        yield group,combined%P


def check(packet, exact, kind):
    data = json.loads(gzip.decompress(packet.read_bytes()))
    expected = json.loads(gzip.decompress(exact.read_bytes()))[data["shape"]]
    native, _ = components()
    directions = native_tests(data["shape"], native)
    count = 0
    for group,combined in evaluate_groups(data,kind,native,directions):
        ref = [[Fraction(x) for x in expected[i]] for i in group]
        reduced = [[v.numerator * pow(v.denominator, -1, P) % P for v in row] for row in ref]
        if not np.array_equal(combined % P, reduced):
            raise ArithmeticError(("Independent polarized source or Q0 mismatch", data["shape"], group[0]))
        count += len(group)
    return {"shape": data["shape"], "kind": kind, "rows": count, "flavour_substitutions": len(directions),
            "source_and_action_entries": 2*count, "prime": P}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--packet", type=Path, required=True)
    ap.add_argument("--exact", type=Path, default=HERE/"data/middle-action.json.gz")
    ap.add_argument("--kind", choices=("traces", "graphs"), required=True)
    ap.add_argument("--receipt", type=Path)
    args = ap.parse_args()
    result = check(args.packet, args.exact, args.kind)
    if args.receipt:
        args.receipt.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result))
