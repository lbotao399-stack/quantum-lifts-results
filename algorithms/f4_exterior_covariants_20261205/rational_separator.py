"""Solve the registered native middle coefficient over Q and verify every defining equation."""
import argparse
import gzip
from hashlib import sha256
import json
from math import gcd, lcm
from pathlib import Path

from flint import fmpz_mat
import numpy as np

from determinant_image import matrix
from integer_frame import COMMON_DENOMINATOR, FIRST, MIDDLE, groups


def evaluation_table(folder, points, shape):
    source = (MIDDLE / f"middle-{shape}.json.gz").read_bytes()
    bank = json.loads(gzip.decompress(source))
    expected = {"middle_packet": sha256(source).hexdigest(), "first": FIRST, "support": 8,
                "denominator": COMMON_DENOMINATOR, "middle_factor": 4}
    if json.loads((folder / "inputs.json").read_bytes()) != expected:
        raise ArithmeticError("The integral table refers to a different middle basis")
    rows = len(bank["recipes"])
    table = np.zeros((rows, 52 * points), dtype=np.int64)
    for g, (key, ids) in enumerate(groups(bank["recipes"])):
        for j in range(points):
            with np.load(folder / f"{g:04}-{FIRST+j}.npz", allow_pickle=False) as src:
                if src["rows"].tolist() != ids or src["values"].shape != (len(ids), 52):
                    raise ArithmeticError("The sparse native middle frame has a missing coordinate")
                if src["values"].dtype != np.int64:
                    raise ArithmeticError("The integral numerator has the wrong type")
                table[ids, 52*j:52*(j+1)] = src["values"]
    return table


def assemble(folder, points):
    table = evaluation_table(folder, points, "4431")
    rows = len(table)
    ech, rank = matrix(table % 1009).rref()
    print("native sparse middle rank", rank, "of", rows, flush=True)
    if rank != rows:
        raise ArithmeticError(("Additional native frame points needed", rank))
    pivots = np.asarray(ech.tolist(), dtype=np.uint16) != 0
    cols = np.argmax(pivots, axis=1)
    square = table[:, cols].copy()
    minor = int(matrix(square % 1009).det())
    if not minor:
        raise ArithmeticError("The selected rational middle frame is singular")
    return square, cols.tolist(), minor


def solve(table, cols, minor):
    # Integer row and column contents only precondition the exact solve.
    row_contents = np.gcd.reduce(table, axis=1)
    reduced = table // row_contents[:, None]
    col_contents = np.gcd.reduce(reduced, axis=0)
    reduced = reduced // col_contents
    n = len(table)
    print("solving", n, "native equations, largest preconditioned entry",
          int(np.max(np.abs(reduced))), flush=True)
    a = fmpz_mat(reduced.tolist())
    b = fmpz_mat(n, 1, [0]*(n-1) + [1])
    z, denominator = a.solve(b).numer_denom()
    if a * z != int(denominator) * b:
        raise ArithmeticError("Rational reconstruction failed the integer system")
    scale = lcm(*map(int, col_contents))
    coefficients = [int(v) * (scale // int(d)) for v, d in zip(z.entries(), col_contents)]
    content = gcd(*coefficients)
    if next(v for v in coefficients if v) < 0:
        content = -content
    coefficients = [v // content for v in coefficients]
    vector = fmpz_mat(n, 1, coefficients)
    exact = fmpz_mat(table.tolist()) * vector
    norm = int(exact[n-1, 0])
    if not norm or any(exact[i, 0] for i in range(n-1)):
        raise ArithmeticError("The native middle pairing is not supported on the last representative")
    return {"first_seed": FIRST, "point_colour_columns": cols, "rows": n,
            "common_denominator": COMMON_DENOMINATOR, "numerator_minor_mod_1009": minor,
            "table_sha256": sha256(table.astype("<i8").tobytes()).hexdigest(),
            "maximum_coefficient_bits": max(abs(x).bit_length() for x in coefficients),
            "primitive_integral_weights_hex": [hex(x) for x in coefficients],
            "last_middle_numerator_hex": hex(norm)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, required=True)
    p.add_argument("--points", type=int, required=True)
    p.add_argument("--frame", type=Path, required=True)
    p.add_argument("--write", type=Path, required=True)
    args = p.parse_args()
    if args.frame.exists():
        with np.load(args.frame, allow_pickle=False) as f:
            square, cols, minor = f["square"], f["columns"].tolist(), int(f["minor"])
    else:
        square, cols, minor = assemble(args.folder, args.points)
        temp = args.frame.with_suffix(".tmp.npz")
        np.savez_compressed(temp, square=square, columns=cols, minor=minor)
        temp.replace(args.frame)
    data = solve(square, cols, minor)
    args.write.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))
    print("exact coefficient verified", data["rows"], "bits", data["maximum_coefficient_bits"], flush=True)
