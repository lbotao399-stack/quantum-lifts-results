"""Replay the reverse Taylor identity in the four-colour basis through five input slots."""
import argparse
from fractions import Fraction
from itertools import accumulate, product
import json
from pathlib import Path

from degree_ten_census import digest, read
from reverse_taylor_bound import INPUTS, operators


def traceless_basis(ops, colours):
    units = [(i, j) for i in range(colours) for j in range(colours) if i != j]
    basis = [{ij: 1} for ij in units]
    basis.extend({(i, i): 1, (i + 1, i + 1): -1} for i in range(colours - 1))
    metric = [[sum(x * right.get((j, i), 0) for (i, j), x in left.items())
               for right in basis] for left in basis]
    inverse = [row[:] for row in metric]
    for i, j in product(range(1, colours), repeat=2):
        inverse[len(units) + i - 1][len(units) + j - 1] = Fraction(
            min(i, j) * (colours - max(i, j)), colours)

    def commutator(left, right):
        matrix = {}
        for (i, j), x in left.items():
            for (k, l), y in right.items():
                if j == k:
                    ops.add(matrix, (i, l), x * y)
                if i == l:
                    ops.add(matrix, (k, j), -x * y)
        partial = list(accumulate(matrix.get((i, i), 0) for i in range(colours)))
        if partial[-1]:
            raise ArithmeticError("A commutator has nonzero trace")
        coords = [matrix.get(ij, 0) for ij in units] + partial[:-1]
        return {k: x for k, x in enumerate(coords) if x}

    return ops.Brackets([[commutator(left, right) for right in basis] for left in basis],
                        metric, inverse)


def calculate(repository, data):
    ops = operators(repository)
    reference = ops.traceless_matrices()
    three = traceless_basis(ops, 3)
    if (three.bracket, three.metric, three.inverse) != (reference.bracket, reference.metric, reference.inverse):
        raise ValueError("The matrix-unit conventions differ from the native three-colour basis")
    four = traceless_basis(ops, 4)
    coefficient_file = data / "reverse-ward-nine.json"
    record = read(coefficient_file)
    if (record["input_sha256"] != INPUTS or (record["spin"], record["flavour"]) != (0, 1)
            or record["degree"] < 5):
        raise ValueError("The native correction has a different scope")
    values = ops.decode(record["coefficients"])
    shear = ops.Ward(four, record["spin"], record["flavour"])
    counts = []
    for i in four.indices:
        words = ops.examples(5, (i,), [(i, j) for j in four.indices])
        def bounded_words():
            for position, word in enumerate(words):
                if position % 128 == 0:
                    ops.canonical.cache_clear()
                yield word
        count, _, _ = ops.system(shear, bounded_words(), values)
        counts.append(count)
        print(i, count, flush=True)
    return dict(colours=4, basis_dimension=four.n, ordered_colour_pairs=four.n**2,
                maximum_input_slots=5, input_sha256=INPUTS, coefficients_sha256=digest(coefficient_file),
                equations_by_first_colour=counts, equations=sum(counts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", required=True, type=Path)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error("The native Ward equations require enabled assertions")
    result = calculate(args.repository.resolve(), args.data)
    raw = (json.dumps(result, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The four-colour Ward receipt differs")
