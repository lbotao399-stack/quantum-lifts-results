"""Predict the protected trace pairings from the common rank-three Weyl measure."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
import json
from math import factorial, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "so6_wrapped_giant"))
from bulk import slater


def trace_products(degree):
    return [powers for count in range(degree // 2, 0, -1)
            for powers in combinations_with_replacement((2, 4, 6), count)
            if sum(powers) == degree]


def amplitudes(powers, vacuum):
    state = slater(vacuum)
    for power in powers:
        following = Counter()
        for weight, value in state.items():
            for slot in range(len(vacuum)):
                dest = list(weight)
                dest[slot] += power
                following[tuple(dest)] += 2 * (-1)**(power // 2) * value
        state = following
    return {weight: value for weight, value in state.items()
            if value and weight[0] > weight[1] > weight[2]}


def predict():
    vacuum = (5, 3, 1)
    vacuum_norm = prod(map(factorial, vacuum))
    gram = {}
    for degree in (2, 4, 6, 8):
        powers = trace_products(degree)
        rows = [amplitudes(word, vacuum) for word in powers]
        matrix = []
        for left in rows:
            row = []
            for right in rows:
                numerator = sum(value * right.get(weight, 0) * prod(map(factorial, weight))
                                for weight, value in left.items())
                coefficient, remainder = divmod(numerator, vacuum_norm)
                if remainder:
                    raise ArithmeticError("Nonintegral occupation coefficient")
                row.append(coefficient)
            matrix.append(row)
        gram[degree] = matrix
    quadratic = gram[2][0][0]
    return {"dotted_first_weights": [[0, 0, degree, 0, 0] for degree in range(9)],
            "survivor_dimensions": [1, 0, 1, 0, 2, 0, 3, 0, 4],
            "blocks": [{"degree": degree, "trace_powers": trace_products(degree),
                        "pairing_over_quadratic_norm_power": [
                            [str(Fraction(x, quadratic**(degree // 2))) for x in row]
                            for row in matrix]} for degree, matrix in gram.items()]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    raw = (json.dumps(predict(), indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ValueError("The protected-pairing prediction differs")
