"""Recover exact homogeneous predecessors from integral evaluations of both middle components."""
import argparse
from fractions import Fraction
from hashlib import sha256
import gzip
import json
from pathlib import Path

from flint import fmpz_mat
import numpy as np

from homogeneous import indices
from incoming_matrix import FAMILIES, HERE, matrix
from integer_obstruction import gather
from rational_image import resolved_terms


RANKS = HERE / "data" / "incoming-ranks.json"
FIRST_COMPONENT = HERE / "data" / "rational"


def read_array(path, rows, columns, digest=None):
    raw = gzip.decompress(path.read_bytes())
    if digest and sha256(raw).hexdigest() != digest:
        raise ArithmeticError("Mismatched integral coordinates in " + path.name)
    return np.frombuffer(raw, dtype="<i8").reshape(rows, columns)


def write_array(path, values):
    raw = values.astype("<i8", copy=False).tobytes()
    tmp = path.with_suffix(".writing")
    tmp.write_bytes(gzip.compress(raw, compresslevel=5, mtime=0))
    tmp.replace(path)
    return sha256(raw).hexdigest()


def pivot_columns(values):
    echelon, rank = matrix(values % 1009).rref()
    if rank != values.shape[0]:
        raise ArithmeticError(("Insufficient independent evaluation columns", rank, values.shape))
    columns = []
    for j in range(echelon.ncols()):
        if echelon[len(columns), j]:
            columns.append(j)
            if len(columns) == rank:
                break
    if len(columns) != rank:
        raise ArithmeticError("Reduced echelon pivots are missing")
    return columns


def build_frame(second_folder, points, destination, ranks):
    selected, _, _ = indices(ranks)
    source_pins = json.loads((FIRST_COMPONENT / "pairings.json").read_bytes())["families"]
    column_count = points * 52
    tests = np.zeros((len(selected), 1851 + column_count), dtype=np.uint16)
    start = 0
    destination.mkdir(parents=True, exist_ok=True)
    for family in FAMILIES:
        info = source_pins[family]
        n = info["rows"]
        where = np.flatnonzero((selected >= start) & (selected < start + n))
        rows = selected[where] - start
        if "numerator_sha256" in info:
            first = read_array(FIRST_COMPONENT / (family + ".i64.gz"), n, 1851, info["numerator_sha256"])
            tests[where, :1851] = first[rows] % 1009
        if resolved_terms(family)[1]:
            second = read_array(second_folder / (family + ".i64.gz"), n, column_count)
            tests[where, 1851:] = second[rows] % 1009
        start += n
    cols = pivot_columns(tests)
    minor = int(matrix(tests[:, cols]).det())
    if not minor:
        raise ArithmeticError("Singular homogeneous evaluation frame")
    first_cols = [j for j in cols if j < 1851]
    second_cols = [j-1851 for j in cols if j >= 1851]
    receipts = {}
    for family in FAMILIES:
        if resolved_terms(family)[1]:
            table = read_array(second_folder / (family + ".i64.gz"), source_pins[family]["rows"], column_count)
            receipts[family] = write_array(destination / (family + ".i64.gz"), table[:, second_cols])
    record = {"first_indices": first_cols, "second_point_colour_indices": second_cols,
              "second_points": points, "second_sha256": receipts, "minor_mod_1009": minor,
              "pivot_row_indices_sha256": sha256(selected.astype("<i4").tobytes()).hexdigest()}
    (destination / "frame.json").write_text(json.dumps(record, separators=(",", ":")) + "\n")
    print(len(first_cols), len(second_cols), minor, flush=True)


def evaluate_rows(requested, folder, frame):
    info = json.loads((FIRST_COMPONENT / "pairings.json").read_bytes())["families"]
    out = np.zeros((len(requested), 3016), dtype=np.int64)
    first_cols = frame["first_indices"]
    width = len(first_cols)
    if width + len(frame["second_point_colour_indices"]) != 3016:
        raise ArithmeticError("Incorrect number of selected integral evaluations")
    start = 0
    for family in FAMILIES:
        n = info[family]["rows"]
        positions = np.flatnonzero((requested >= start) & (requested < start + n))
        rows = requested[positions] - start
        start += n
        if not len(rows):
            continue
        if "numerator_sha256" in info[family]:
            values = read_array(FIRST_COMPONENT / (family + ".i64.gz"), n, 1851, info[family]["numerator_sha256"])
            out[positions, :width] = values[np.ix_(rows, first_cols)]
        if family in frame["second_sha256"]:
            values = read_array(folder / (family + ".i64.gz"), n, 3016-width, frame["second_sha256"][family])
            out[positions, width:] = values[rows]
    return out


def solve_on_support(pivots, target, chosen, columns):
    if not len(chosen):
        return [] if not np.any(target) else None
    selected = pivots[chosen]
    square = selected[:, columns]
    # Cancel common integral coordinate factors from equations, including the RHS.
    contents = np.gcd(np.gcd.reduce(square, axis=0), target[columns])
    result = fmpz_mat((square // contents).T.tolist()).solve(
        fmpz_mat(len(columns), 1, (target[columns] // contents).tolist()))
    numerators, denominator = result.numer_denom()
    # Certify the result on the entire injective image frame, even for a reduced support.
    if numerators.transpose() * fmpz_mat(selected.tolist()) != int(denominator) * fmpz_mat([target.tolist()]):
        return None
    return [Fraction(int(v), int(denominator)) for v in numerators.entries()]


def relation(row, folder, ranks):
    selected, _, free = indices(ranks)
    if row not in free:
        raise ValueError("Choose a free predecessor index from the complement of the 3016 pivot rows")
    frame = json.loads((folder / "frame.json").read_bytes())
    if sha256(selected.astype("<i4").tobytes()).hexdigest() != frame["pivot_row_indices_sha256"]:
        raise ArithmeticError("The predecessor pivot order changed")
    values = evaluate_rows(np.append(selected, row), folder, frame)
    pivots, target = values[:-1], values[-1]
    modular = matrix(pivots % 1009)
    if int(modular.det()) != frame["minor_mod_1009"] or not frame["minor_mod_1009"]:
        raise ArithmeticError("The integral pivot action has changed")
    mod = modular.transpose().solve(matrix(target.reshape(-1, 1) % 1009))
    chosen = np.array([i for i in range(len(selected)) if mod[i, 0]], dtype=np.int64)
    cols = pivot_columns(pivots[chosen]) if len(chosen) else []
    coefficients = solve_on_support(pivots, target, chosen, cols)
    if coefficients is None:
        chosen = np.arange(len(selected))
        coefficients = solve_on_support(pivots, target, chosen, chosen)
    if coefficients is None:
        raise ArithmeticError("The exact full native system has a residual")
    entries = [[int(selected[i]), str(-v)] for i, v in zip(chosen, coefficients) if v]
    return {"free_predecessor": row, "free_coefficient": 1, "pivot_terms": entries,
            "zero_integral_residuals": len(target), "minor_mod_1009": frame["minor_mod_1009"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="task", required=True)
    pack = sub.add_parser("pack")
    pack.add_argument("--family", choices=FAMILIES, required=True)
    pack.add_argument("--checkpoints", type=Path, required=True)
    pack.add_argument("--points", type=int, required=True)
    pack.add_argument("--out", type=Path, required=True)
    build = sub.add_parser("frame")
    build.add_argument("--second", type=Path, required=True)
    build.add_argument("--points", type=int, required=True)
    build.add_argument("--out", type=Path, required=True)
    solve = sub.add_parser("relation")
    solve.add_argument("row", type=int)
    solve.add_argument("--frame", type=Path, required=True)
    solve.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    ranks = json.loads(RANKS.read_bytes())
    if args.task == "pack":
        if not resolved_terms(args.family)[1]:
            parser.error("The second component of this family is identically zero")
        table = gather(args.checkpoints, args.family, np.arange(args.points * 52), component=1)
        print(args.family, table.shape, write_array(args.out, table))
    elif args.task == "frame":
        build_frame(args.second, args.points, args.out, ranks)
    else:
        report = relation(args.row, args.frame, ranks)
        args.out.write_text(json.dumps(report, separators=(",", ":")) + "\n")
        print(args.row, len(report["pivot_terms"]), report["zero_integral_residuals"])
