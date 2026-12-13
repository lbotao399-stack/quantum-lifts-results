"""Independent exact checks of the PR21 endpoint and length-four claims.

Characters are extracted from the supersymmetric Jacobi--Trudi determinant,
not either of PR21's cell-filling or strip-removal recursions. Matrix brackets
and faithful colour determinants are built directly. The pinned native
letter kernel is used only to authenticate its isolated scalar/fermion signs.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
import importlib.util
from itertools import permutations, product
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ROUTE = ROOT / "algorithms/performance_completion_20261212/second_order_route.json"
ARCHIVE = ROOT / "algorithms/su3_ward_next_20261213/closed_source_receipt.json"
LETTERS = ROOT / "algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/vendor/fortuity/full/letters.py"


def partitions(total, bound=None):
    if total == 0:
        yield ()
    else:
        for first in range(min(total, total if bound is None else bound), 0, -1):
            for tail in partitions(total - first, first):
                yield (first,) + tail


def highest(shape):
    return (shape[0], shape[1] if len(shape) > 1 else 0) + tuple(sum(row >= column for row in shape[2:]) for column in (1, 2, 3))


@cache
def complete_terms(degree):
    if degree < 0:
        return ()
    return tuple((left, degree - left - sum(odd), *odd)
                 for odd in product((0, 1), repeat=3)
                 for left in range(degree - sum(odd) + 1))


@cache
def complete_product_coefficient(degrees, weight):
    if sum(degrees) != sum(weight) or any(x < 0 for x in weight):
        return 0
    if not degrees:
        return int(not any(weight))
    if max(weight[2:]) > len(degrees):
        return 0
    return sum(complete_product_coefficient(degrees[1:], tuple(a-b for a, b in zip(weight, term)))
               for term in complete_terms(degrees[0])
               if all(a >= b for a, b in zip(weight, term)))


@cache
def determinant_products(shape):
    terms = Counter()
    for perm in permutations(range(len(shape))):
        degrees = tuple(shape[i] - i + perm[i] for i in range(len(shape)))
        if min(degrees) < 0:
            continue
        sign = (-1) ** sum(perm[i] > perm[j] for i in range(len(shape)) for j in range(i+1, len(shape)))
        terms[tuple(sorted((x for x in degrees if x), reverse=True))] += sign
    return tuple((degrees, multiplicity) for degrees, multiplicity in sorted(terms.items()) if multiplicity)


def character(shape, weight):
    return sum(mult * complete_product_coefficient(degrees, tuple(weight))
               for degrees, mult in determinant_products(tuple(shape)))


def matrix_unit(i, j):
    return tuple(int((r, c) == (i, j)) for r in range(3) for c in range(3))


def matrix_difference(a, b):
    return tuple(x-y for x, y in zip(a, b))


def matrix_product(a, b):
    return tuple(sum(a[3*i+k] * b[3*k+j] for k in range(3)) for i in range(3) for j in range(3))


def bracket(a, b):
    return matrix_difference(matrix_product(a, b), matrix_product(b, a))


def pairing(a, b):
    return sum(a[3*i+j] * b[3*j+i] for i in range(3) for j in range(3))


def determinant(rows):
    rows = [list(map(Fraction, row)) for row in rows]
    result = Fraction(1)
    for column in range(len(rows)):
        pivot = next((i for i in range(column, len(rows)) if rows[i][column]), None)
        if pivot is None:
            return 0
        if pivot != column:
            rows[column], rows[pivot] = rows[pivot], rows[column]
            result *= -1
        value = rows[column][column]
        result *= value
        for i in range(column+1, len(rows)):
            scale = rows[i][column] / value
            rows[i] = [x-scale*y for x, y in zip(rows[i], rows[column])]
    assert result.denominator == 1
    return result.numerator


def native_letter_check():
    expected_hash = "0b3561e55f22d5135f2a04ba2996f1652e92af135556a7388fd423974072c8c5"
    assert sha256(LETTERS.read_bytes()).hexdigest() == expected_hash
    spec = importlib.util.spec_from_file_location("review_native_letters", LETTERS)
    native = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(native)
    indices = tuple((a, b) for degree in range(3) for a in range(degree+1) for b in (degree-a,))
    rows = []
    scalar = (0, 0, (0,))
    for source in indices:
        action = native.Q_letter((*source, (0, 1, 2)))
        for partner in indices:
            fermion = (*partner, (1, 2))
            forward = sum(c for c, left, right in action if (left, right) == (scalar, fermion))
            reverse = sum(c for c, left, right in action if (left, right) == (fermion, scalar))
            assert (forward, reverse) == (-int(source == partner), int(source == partner))
            rows.append({"field_strength_jet": source, "fermion_jet": partner,
                         "ordered_coefficients": [forward, reverse]})
    return {"native_sha256": expected_hash, "all_dotted_indices_of_total_at_most_two": indices,
            "pair_checks": len(rows), "rows": rows}


def run():
    route = json.loads(ROUTE.read_bytes())
    archived = json.loads(ARCHIVE.read_bytes())
    sources = [p for p in partitions(14) if len(p) < 3 or p[2] <= 3]
    targets = {highest(p): p for p in partitions(12) if len(p) < 3 or p[2] <= 3}
    pairs = [(p, targets[h]) for p in sources
             if (h := tuple(a+b for a, b in zip(highest(p), (2, 2, -2, -2, -2)))) in targets]
    assert len(sources) == 130 and len(pairs) == 5
    assert [[list(p), list(q)] for p, q in pairs] == archived["pairs"]
    rows = []
    for item, old in zip(route["ordered_candidates"], archived["rows"]):
        counts = [[character(p, item["source"]), character(q, item["target"])] for p, q in pairs]
        assert counts == old["counts"], (item["source"], counts, old["counts"])
        assert all(value >= 0 for pair in counts for value in pair)
        rows.append({"source": item["source"], "target": item["target"], "counts": counts})
    assert len(rows) == len(route["ordered_candidates"]) == len(archived["rows"]) == 21
    matrix_basis = tuple(matrix_unit(i, j) for i in range(3) for j in range(3) if i != j) + (
        matrix_difference(matrix_unit(0, 0), matrix_unit(1, 1)),
        matrix_difference(matrix_unit(1, 1), matrix_unit(2, 2)))
    witnesses = ((6, 0, 2), (6, 1, 1), (6, 2, -2), (6, 3, -1),
                 (6, 4, -1), (6, 5, 1), (0, 2, 1), (3, 5, 1))
    for target, (a, b, coefficient) in zip(matrix_basis, witnesses):
        assert bracket(matrix_basis[a], matrix_basis[b]) == tuple(coefficient * x for x in target)
    probes = ((0, 0, 2, 2, 6), (0, 0, 2, 3, 4), (0, 0, 2, 6, 2),
              (0, 1, 2, 2, 5), (0, 2, 0, 2, 6), (0, 2, 0, 3, 4))
    trees = [[pairing(matrix_basis[probe[4]], bracket(matrix_basis[probe[i]],
              bracket(matrix_basis[probe[j]], bracket(matrix_basis[probe[k]], matrix_basis[probe[3]]))))
              for i, j, k in permutations(range(3))] for probe in probes]
    assert determinant(trees) == 128
    independent = [[pairing(matrix_basis[e], bracket(matrix_basis[(0, 3, 4)[i]],
                    bracket(matrix_basis[(0, 3, 4)[j]], bracket(matrix_basis[(0, 3, 4)[k]], matrix_basis[d]))))
                    for i, j, k in permutations(range(3))]
                   for d, e in ((0, 2), (1, 4), (2, 0), (3, 5), (4, 1), (6, 7))]
    assert determinant(independent) == -9
    complete_product_coefficient.cache_clear()
    return {"reviewed_scientific_commit": "828828aa0ea3551f6edbafabb0b9edd7ba6d918a",
            "reviewed_archival_commit": "b8e9d896e97bfe01d2b9591e25e8103d516b0cf4",
            "route_sha256": sha256(ROUTE.read_bytes()).hexdigest(),
            "closed_source_receipt_sha256": sha256(ARCHIVE.read_bytes()).hexdigest(),
            "jacobi_trudi": {"source_partitions": len(sources), "pairs": pairs,
                             "coefficient_checks": len(rows)*len(pairs)*2, "rows": rows},
            "bracket_span": {"basis": matrix_basis, "witnesses": witnesses, "dimension": 8},
            "native_f_only_coefficient_test": native_letter_check(),
            "faithful_tree_determinants": {"production": 128, "independent": -9,
                                           "production_matrix": trees, "independent_matrix": independent},
            "scope": "Independent endpoint and isolated classical-coefficient review. Full Ward equations and the completed derivative-free source theorem are inherited inputs, not recalculated here.",
            "score_change": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = run()
    encoded = json.dumps(result, indent=2) + "\n"
    if args.verify:
        assert json.loads(args.verify.read_bytes()) == json.loads(encoded)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(encoded)
    print(json.dumps({"coefficient_checks": result["jacobi_trudi"]["coefficient_checks"],
                      "native_pair_checks": result["native_f_only_coefficient_test"]["pair_checks"],
                      "bracket_span": 8, "faithful_determinants": [128, -9], "score_change": 0}))
