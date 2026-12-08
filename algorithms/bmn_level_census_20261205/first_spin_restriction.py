"""Determine the entire exceptional spin-one Cartan image and its two missing highest vectors."""
import argparse
from collections import Counter
from functools import cache
from itertools import combinations, permutations
import json
from math import comb, prod
from pathlib import Path

import numpy as np

from cartan_kernel import coefficient_rows
from highest_product_minor import run as products
from level_coverage import coverage
from modular_minors import minor
from product_quotient import recipes_at


# Trace, determinant and number of elements in the rank-two Weyl representation.
WEYL = ((2, 1, 1), (-2, 1, 1), (1, 1, 2), (-1, 1, 2), (0, -1, 6))


@cache
def symmetric(trace, det, degree):
    if degree < 0:
        return 0
    if degree == 0:
        return 1
    return trace*symmetric(trace, det, degree-1)-det*symmetric(trace, det, degree-2)


def average(total):
    value, remainder = divmod(total, 12)
    if remainder:
        raise ArithmeticError("Nonintegral Weyl multiplicity")
    return value


def cartan_character():
    table = Counter()
    for k in range(7):
        copies = average(sum(n*t*d**k*symmetric(t, d, 13-2*k) for t,d,n in WEYL))
        for pair in combinations(range(3), 2):
            weight = tuple(x+int(i in pair) for i,x in enumerate((13-k, k, 0)))
            if sorted(weight, reverse=True) == list(weight):
                table[weight] += copies
    return table


@cache
def ordinary(weight):
    return average(sum(n*t*sum(prod(symmetric(t, d, w-1+int(i == species))
                                   for i,w in enumerate(weight)) for species in range(3)) for t,d,n in WEYL))


def by_alternation(weight):
    rho = (2, 1, 0)
    return sum((-1)**sum(i < j for i, j in combinations(order, 2))
               * ordinary(tuple(w+r-o for w,r,o in zip(weight, rho, order))) for order in permutations(rho))


def orbit_polynomial(fermion_slot):
    linear = ((1, 0), (0, 1), (-1, -1))
    row = Counter()
    for order in permutations(range(3)):
        x, y = linear[order[1]]
        for k in range(13):
            power = comb(12, k)*x**k*y**(12-k)
            for even, c in enumerate(linear[order[0]]):
                for odd, v in enumerate(linear[order[fermion_slot]]):
                    for species in range(3):
                        powers = [k, 12-k]+[0]*6
                        powers[2*species+even] += 1
                        mask = 1 << (2*species+odd)
                        row[(mask, *powers)] += 2*power*c*v
    return {m: c for m,c in row.items() if c}


def cokernel_minor(packet):
    family, _ = recipes_at("G2", (13, 1, 1), 1)
    rows = []
    for terms in packet["witnesses"]:
        row = Counter()
        for (c, _), part in zip(terms, coefficient_rows("G2", family, [word for _,word in terms])):
            for m,v in part.items():
                row[m] += c*v
        rows.append(row)
    rows.extend(orbit_polynomial(k) for k in (0, 1))
    monomials = sorted(set().union(*rows))
    p = 1000003
    matrix = np.array([[r.get(m,0) % p for m in monomials] for r in rows], dtype=np.int64)
    chosen, cols, det = minor(matrix, p)
    if len(chosen) != 9 or not det:
        raise ArithmeticError("The seven native products and the two Weyl sums do not span the target")
    return dict(prime=p, determinant=det, rows=len(rows), columns=[monomials[j] for j in cols])


def calculate(repository, data):
    census = coverage(repository, data, "G2")
    character = cartan_character()
    packets, rows = [], []
    target = image = cohomology = 0
    for b in census["blocks"]:
        if b["spin"] != 1:
            continue
        weight = tuple(b["weight"])
        multiplicity = character[weight]
        if multiplicity != by_alternation(weight):
            raise ArithmeticError(("Cartan flavour characters differ", weight))
        rank = 0
        if multiplicity:
            packet = products(repository, "G2", weight, 1, 16)
            rank = packet["rank"]
            packets.append(packet)
        if b["cohomology"] is None or rank != b["cohomology"] or rank > multiplicity:
            raise ArithmeticError(("The complete spin-one sector is required", weight))
        i,j,k = weight
        dimension = (i-j+1)*(j-k+1)*(i-k+2)//2
        target += dimension*multiplicity
        image += dimension*rank
        cohomology += dimension*b["cohomology"]
        rows.append(dict(weight=weight, dimension=dimension, cartan=multiplicity, image=rank))
    total = average(sum(n*3*t*sum(symmetric(t,d,i)*symmetric(t,d,j)*symmetric(t,d,13-i-j)
                                   for i in range(14) for j in range(14-i)) for t,d,n in WEYL))
    if len(rows) != 27 or target != total:
        raise ArithmeticError("The flavour dimensions differ from the unrefined Weyl calculation")
    exceptional, = (c for c in rows if c["cartan"] != c["image"])
    source, = (r for r in packets if tuple(r["weight"]) == (13, 1, 1))
    if (exceptional["weight"], exceptional["cartan"], exceptional["image"]) != ((13,1,1), 9, 7):
        raise ArithmeticError("Unexpected exceptional multiplicity")
    return dict(group="G2", level=30, spin=1, cohomology_dimension=cohomology,
                cartan_dimension=target, image_dimension=image,
                cokernel_dimension=target-image, weights=rows, product_minors=packets,
                cokernel_minor=cokernel_minor(source))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", required=True, type=Path)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    result = calculate(a.repository.resolve(), a.data)
    a.out.write_text(json.dumps(result, separators=(",", ":"))+"\n")
    print(result["cartan_dimension"], result["image_dimension"], result["cokernel_dimension"],
          result["cokernel_minor"]["determinant"])
