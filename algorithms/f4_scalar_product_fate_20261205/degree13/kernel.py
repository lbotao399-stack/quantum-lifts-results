"""Construct all native homogeneous source directions for the surjective scalar differential."""
import argparse
import gzip
from hashlib import sha256
import json
from math import lcm
from pathlib import Path

from flint import fmpq_mat, fmpz_mat

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def homogeneous(folder):
    action = load(folder / "action.json.gz")
    proof = load(folder / "decision.json.gz")
    rows = action["row_numerators"]
    den = action["row_denominators"]
    source_ids = proof["independent_source_rows"]
    evaluation_ids = proof["image_minor_columns"]
    pivot_set = set(source_ids)
    free_ids = [i for i in range(len(rows)) if i not in pivot_set]
    if (len(pivot_set), len(free_ids), len(set(evaluation_ids))) != (174, 825, 174):
        raise ArithmeticError("The pivot coordinates do not give the full native splitting")
    square = fmpq_mat([[rows[i][j] for i in source_ids] for j in evaluation_ids])
    rhs = fmpq_mat([[rows[i][j] for i in free_ids] for j in evaluation_ids])
    coefficients = square.solve(rhs, algorithm="dixon")
    result, numerators, denominators = [], [], []
    for k, source in enumerate(free_ids):
        column = [coefficients[t, k] for t in range(len(source_ids))]
        common = lcm(*(int(c.denominator) for c in column))
        numerators.append([int(c * common) for c in column])
        denominators.append(common)
        direction = [[source, 1, 1]]
        for i, c in zip(source_ids, column):
            if c:
                native = -c * den[i] / den[source]
                direction.append([i, int(native.numerator), int(native.denominator)])
        result.append(direction)
    actual = fmpz_mat(numerators) * fmpz_mat([rows[i] for i in source_ids])
    expected = fmpz_mat([[v * d for v in rows[i]] for i, d in zip(free_ids, denominators)])
    if actual != expected:
        raise ArithmeticError("Nonzero homogeneous residual in the original evaluation frame")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE / "data")
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    basis = homogeneous(args.data)
    raw = json.dumps(basis, separators=(",", ":")).encode()
    if args.write:
        args.write.write_bytes(gzip.compress(raw, mtime=0))
    elif raw != gzip.decompress((args.data / "kernel.json.gz").read_bytes()):
        raise ArithmeticError("The published native kernel changed")
    print(json.dumps({"free_directions": len(basis), "exact_zero_coordinates": 180 * len(basis),
                      "uncompressed_sha256": sha256(raw).hexdigest()}))
