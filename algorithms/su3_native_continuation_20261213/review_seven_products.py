"""Exact follow-up to the retained eight-product Cartan rank shortfall."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from math import gcd, lcm
from pathlib import Path

from closed_classes import add
from closed_six import bareiss, rational_determinant


PACKAGE = Path(__file__).resolve().parent


def calculate():
    path = PACKAGE/"closed_seven.json"
    result = json.loads(path.read_bytes())
    assert result["status"] == "independence_not_established"
    assert len(result["representatives"]) == 8
    columns = [{(int(mask), even): coefficient for mask, even, coefficient in poly}
               for poly in result["cartan_polynomials"]]
    keys = sorted(set().union(*columns))
    basis, selected = {}, []
    for key in keys:
        row = [Fraction(poly.get(key, 0)) for poly in columns]
        for pivot, vector in sorted(basis.items()):
            factor = row[pivot]
            if factor:
                row = [a-factor*b for a, b in zip(row, vector)]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is not None:
            factor = row[pivot]
            basis[pivot] = [value/factor for value in row]
            selected.append(key)
    pivots = sorted(basis)
    for pivot in reversed(pivots):
        for before in pivots:
            if before < pivot:
                factor = basis[before][pivot]
                basis[before] = [a-factor*b for a, b in zip(basis[before], basis[pivot])]
    matrix = [[columns[j].get(key, 0) for j in pivots] for key in selected]
    determinant = bareiss(matrix)
    assert determinant and determinant == rational_determinant(matrix)
    relations = []
    for free in sorted(set(range(8))-set(pivots)):
        vector = [Fraction(0)]*8
        vector[free] = 1
        for pivot in pivots:
            vector[pivot] = -basis[pivot][free]
        denominator = lcm(*(x.denominator for x in vector))
        integer = [int(x*denominator) for x in vector]
        divisor = gcd(*integer)
        integer = [x//divisor for x in integer]
        assert all(sum(integer[j]*columns[j].get(key, 0) for j in range(8)) == 0 for key in keys)
        trace = Counter()
        for coefficient, poly in zip(integer, result["representatives"]):
            for word, value in poly:
                word = tuple(tuple(tuple(letter) for letter in row) for row in word)
                add(trace, word, coefficient*value)
        relations.append(dict(coefficients=integer, exact_Cartan_residual_terms=0,
                              unreduced_trace_terms=len(trace),
                              unreduced_trace=[[word, value] for word, value in sorted(trace.items())]))
    letters = result["letters"]
    labels = []
    for mask, even in selected:
        labels.append(dict(mask=str(mask), even=even, scalar_jet=letters[even//2][:2],
                           scalar_diagonal=even % 2,
                           ordered_ghost_factors=[dict(jet=letters[i//2][:2], diagonal=i % 2)
                                                 for i in range(2*len(letters)) if mask >> i & 1]))
    return dict(schema="su3-seven-product-exact-Cartan-rank-review-v1",
                negative_receipt_sha256=sha256(path.read_bytes()).hexdigest(),
                followup_implementation_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                exact_Cartan_image_rank=len(pivots), independent_representatives_one_based=[i+1 for i in pivots],
                Cartan_minor=dict(row_labels=labels, matrix=matrix, determinant=determinant),
                complete_Cartan_relations=relations,
                scope="Six independent native-closed classes are proved. The two exact Cartan dependencies alone do not assert native cohomology dependencies or exact full cohomology dimension.",
                score_change=0)


if __name__ == "__main__":
    result = calculate()
    (PACKAGE/"review_seven_products.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({k: v for k, v in result.items() if k not in ("complete_Cartan_relations", "Cartan_minor")}))
    print(json.dumps(dict(determinant=result["Cartan_minor"]["determinant"],
                          relations=[row["coefficients"] for row in result["complete_Cartan_relations"]])))
