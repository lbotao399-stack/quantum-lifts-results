"""Contract the full defining-matrix trace polynomials in each native colour space."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
import json
from math import factorial
from pathlib import Path


def generators(group):
    if group == "SO(7)":
        for i, j in combinations(range(7), 2):
            yield {(i, j): 1, (j, i): -1}
        return
    if group != "USp(6)":
        raise ValueError(group)
    for i, j in product(range(3), repeat=2):
        yield {(i, j): 1, (j + 3, i + 3): -1}
    for i, j in combinations_with_replacement(range(3), 2):
        yield {(i, j + 3): 1, (j, i + 3): 1}
        yield {(i + 3, j): 1, (j + 3, i): 1}


def coefficient_matrix(group):
    size = 7 if group == "SO(7)" else 6
    basis = list(generators(group))
    if len(basis) != size * (size + (1 if size == 6 else -1)) // 2:
        raise ArithmeticError("The generators do not have the full algebra dimension")
    edges = [[] for _ in range(size)]
    norms = []
    occupied = set()
    for slot, matrix in enumerate(basis):
        if occupied.intersection(matrix):
            raise ArithmeticError("The colour generators are not trace orthogonal")
        occupied.update(matrix)
        for (i, j), x in matrix.items():
            if size == 7:
                if matrix.get((j, i)) != -x:
                    raise ArithmeticError("Invalid skew generator")
            else:
                # Symmetry of JX is equivalent to X^t J + JX = 0.
                row = (i + 3) % 6
                sign = 1 if row < 3 else -1
                transpose_sign = 1 if j < 3 else -1
                if sign * x != transpose_sign * matrix.get(((j + 3) % 6, row), 0):
                    raise ArithmeticError("Invalid symplectic generator")
            edges[i].append((j, 1 << (4 * slot), x))
        norm = sum(x*x for x in matrix.values())
        if norm not in (1, 2):
            raise ArithmeticError("Unexpected defining trace metric on a colour coordinate")
        norms.append(norm)
    return edges, norms


def trace_polynomials(edges):
    traces = {power: Counter() for power in (2, 4, 6)}
    for first in range(len(edges)):
        paths = [Counter() for _ in edges]
        paths[first][0] = 1
        for power in range(1, 7):
            following = [Counter() for _ in edges]
            for i, row in enumerate(edges):
                for j, variable, sign in row:
                    for monomial, value in paths[i].items():
                        following[j][monomial + variable] += sign * value
            paths = following
            if power in traces:
                traces[power].update(paths[first])
    return {power: {m: c for m, c in trace.items() if c}
            for power, trace in traces.items()}


def multiply(left, right):
    result = Counter()
    for key, value in left.items():
        for other, coefficient in right.items():
            result[key + other] += value * coefficient
    return {m: c for m, c in result.items() if c}


def calculate(group):
    edges, norms = coefficient_matrix(group)
    traces = trace_polynomials(edges)
    polynomials = {(): {0: 1}}
    blocks = []
    quadratic = None
    factorials = [factorial(i) for i in range(9)]
    for degree in range(2, 9, 2):
        words = []
        for word, poly in tuple(polynomials.items()):
            for power, trace in traces.items():
                if sum(word) + power == degree and (not word or word[-1] <= power):
                    new = (*word, power)
                    polynomials[new] = multiply(poly, trace)
                    words.append(new)
        words.sort(key=lambda w: (-len(w), w))
        # The reference is the propagator of one norm-two colour coordinate.
        # All such common factors cancel against the measured quadratic norm.
        weights = {}
        for word in words:
            for monomial in polynomials[word]:
                if monomial in weights:
                    continue
                remaining = monomial
                multiplicity = 1
                for norm in norms:
                    power = remaining & 15
                    multiplicity *= factorials[power] * (2 // norm)**power
                    remaining >>= 4
                    if not remaining:
                        break
                weights[monomial] = multiplicity
        matrix = [[sum(x * polynomials[right].get(m, 0) * weights[m]
                       for m, x in polynomials[left].items())
                   for right in words] for left in words]
        if degree == 2:
            quadratic = matrix[0][0]
        blocks.append({"degree": degree, "trace_powers": words,
                       "monomials": [len(polynomials[word]) for word in words],
                       "gram_in_colour_propagator_units": matrix,
                       "pairing_over_quadratic_norm_power": [
                           [str(Fraction(x, quadratic**(degree // 2))) for x in row]
                           for row in matrix]})
    return {"group": group, "trace_metric_diagonal": norms, "blocks": blocks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", choices=("SO(7)", "USp(6)"), required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    raw = (json.dumps(calculate(args.group), indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ValueError("Native Wick contraction differs from the committed result")
