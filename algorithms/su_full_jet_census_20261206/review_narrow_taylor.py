"""Reconstruct the narrow Taylor counts from signed cochain and permutation characters."""
import argparse
from collections import Counter
import csv
import gzip
from itertools import combinations, permutations
import json
from math import factorial, prod
from pathlib import Path
import sys


def flavour_multiplicity(ordinary, highest):
    total = 0
    for perm in permutations((2, 1, 0)):
        weight = tuple(v + d - e for v, d, e in zip(highest, (2, 1, 0), perm, strict=True))
        sign = (-1)**sum(i < j for i, j in combinations(perm, 2))
        total += sign * ordinary[weight]
    return total


def diagonal_singlet():
    # All polynomials in two independent traceless diagonal entries of each
    # field. Omitting the Weyl projection only enlarges this test space.
    chars = Counter({(0, 0, 0, 0): 1})
    for site in range(2):
        for size in (1, 2, 3):
            for subset in combinations(range(3), size):
                powers = Counter()
                for (y, i, j, k), value in chars.items():
                    bound = min(9-y, (12-i-j-k)//size)
                    if size == 2:
                        bound = min(bound, 1)
                    for copies in range(bound+1):
                        w = tuple(v + copies*(t in subset) for t, v in enumerate((i, j, k)))
                        powers[y+copies, *w] += value
                chars = powers
    ordinary = Counter({(i,j,k): m for (y,i,j,k),m in chars.items() if y == 9 and i+j+k == 12})
    return flavour_multiplicity(ordinary, (4, 4, 4))


def cycle_weights(cycles, cap):
    coeffs = [1] + [0]*cap
    for k in cycles:
        odd = 3*(-1)**(k-1)
        coeffs = [odd*c + (2*coeffs[i-k] if i >= k else 0) for i,c in enumerate(coeffs)]
    return coeffs


def counts(repository, data, n, q, cutoff):
    path = repository / "algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/src"
    sys.path.insert(0, str(path))
    from exact_dims import character, partitions

    pure = Counter()
    with gzip.open(data/f"su{n}-cochains.csv.gz", "rt") as stream:
        for r in csv.DictReader(stream):
            if int(r["j"]) != 2*q or int(r["n_plus"]) or int(r["n_minus"]):
                continue
            w = tuple(int(r[f"theta_{i}"]) for i in (1, 2, 3))
            if int(r["N"]) != n or sum(w) != q:
                raise ValueError("A pure charge has the wrong degree")
            pure[w] += int(r["C"])*(-1)**int(r["Y"])*int(r["finite"])
    dominant = sorted(w for w in pure if w[0] >= w[1] >= w[2])
    if len(pure) != (q+1)*(q+2)//2:
        raise ArithmeticError("Incomplete pure charge inventory")
    shapes = {}
    for highest in dominant:
        shape = tuple(sum(k >= i for k in highest) for i in range(1, highest[0]+1))
        shapes[shape] = flavour_multiplicity(pure, highest)
    if min(shapes.values()) < 0:
        raise ArithmeticError("Negative narrow Schur multiplicity")
    cap = cutoff-2*q
    numerators = [0]*(cap+1)
    for cycles in partitions(q):
        size = factorial(q)//prod(k**m * factorial(m) for k,m in Counter(cycles).items())
        trace = sum(h*character(shape, cycles) for shape,h in shapes.items())
        for dots, value in enumerate(cycle_weights(cycles, cap)):
            numerators[dots] += size*trace*value
    levels = {}
    for dots, numerator in enumerate(numerators):
        value, rem = divmod(numerator, factorial(q))
        if rem or value < 0:
            raise ArithmeticError("Nonintegral or negative projected character")
        levels[2*q+dots] = value
    return levels


def review(repository, data):
    results = {}
    for n, q, cutoff in ((3,12,30), (3,13,30), (4,12,28)):
        if q == 13:
            record = json.loads((data/"su3-narrow-ward.json").read_bytes())["degrees"]["13"]["closed_by_level"]
        else:
            record = json.loads((data/f"su{n}-degree12-restriction.json").read_bytes())["narrow_closed_by_level"]
        levels = counts(repository, data, n, q, cutoff)
        if {str(j):v for j,v in levels.items()} != record:
            raise ArithmeticError(("The independently reconstructed Schur character differs", n, q))
        results[f"su{n}_degree{q}"] = levels
    singlet = diagonal_singlet()
    if singlet != 0:
        raise ArithmeticError("The full Cartan cochain space contains an unexpected singlet")
    return dict(closed_by_level=results, su3_length_nine_diagonal_singlets=singlet)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--verify", type=Path)
    a = p.parse_args()
    result = review(a.repository.resolve(), a.data)
    raw = json.dumps(result, indent=2) + "\n"
    if a.verify and a.verify.read_bytes() != raw.encode():
        raise ArithmeticError("The independent character receipt differs")
    print(raw, end="")
