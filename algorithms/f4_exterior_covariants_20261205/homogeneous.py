"""Construct every predecessor relation on the certified native rank minor."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from incoming_matrix import FAMILIES, HERE, matrix


def indices(record):
    pivot_rows = np.array(record["rows"])
    pivot_cols = np.array(record["columns"])
    if (len(set(pivot_rows)) != 3016 or len(pivot_rows) != 3016
            or len(set(pivot_cols)) != 3016 or len(pivot_cols) != 3016):
        raise ArithmeticError("The certified rank minor has the wrong size")
    free_rows = np.setdiff1d(np.arange(10007), pivot_rows)
    return pivot_rows, pivot_cols, free_rows


def modular(archives, record, output=None):
    pivot_rows, pivot_cols, free_rows = indices(record)
    blocks = []
    for family in FAMILIES:
        raw = gzip.decompress((archives / (family + ".u16.gz")).read_bytes())
        pin = record["families"][family]
        if sha256(raw).hexdigest() != pin["coordinates_sha256"]:
            raise ArithmeticError("The native action changed in " + family)
        blocks.append(np.frombuffer(raw, dtype="<u2").reshape(pin["rows"], 3720))
    original = np.concatenate(blocks)
    pivot_images = matrix(original[pivot_rows])
    square = matrix(original[np.ix_(pivot_rows, pivot_cols)])
    determinant = int(square.det())
    if determinant != 207:
        raise ArithmeticError("The native homogeneous minor failed")
    inverse = square.inv()
    digest = sha256()
    nonzero = []
    if output:
        output.mkdir(parents=True, exist_ok=True)
    for start in range(0, len(free_rows), 128):
        batch = free_rows[start:start+128]
        coefficients = matrix(original[np.ix_(batch, pivot_cols)]) * inverse
        if coefficients * pivot_images != matrix(original[batch]):
            raise ArithmeticError("A homogeneous relation failed on the full native matrix")
        values = np.array(coefficients.tolist(), dtype="<u2")
        nonzero.extend(np.count_nonzero(values, axis=1).tolist())
        raw = values.tobytes()
        digest.update(raw)
        if output:
            path = output / f"{start:04}.u16.gz"
            path.write_bytes(gzip.compress(raw, compresslevel=5, mtime=0))
    return {
        "prime": record["prime"], "minor": determinant, "pivot_rows": len(pivot_rows),
        "free_predecessor_rows": len(free_rows), "tested_middle_coordinates": original.shape[1],
        "zero_residual_entries": len(free_rows) * original.shape[1],
        "coefficient_entries": len(free_rows) * len(pivot_rows),
        "coefficient_sha256": digest.hexdigest(),
        "zero_image_rows": nonzero.count(0), "single_pivot_rows": nonzero.count(1),
        "maximum_pivot_support": max(nonzero),
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archives", type=Path, default=HERE / "data" / "incoming")
    ap.add_argument("--ranks", type=Path, default=HERE / "data" / "incoming-ranks.json")
    ap.add_argument("--coefficients", type=Path)
    ap.add_argument("--write", type=Path)
    args = ap.parse_args()
    report = modular(args.archives, json.loads(args.ranks.read_bytes()), args.coefficients)
    encoded = json.dumps(report, indent=2) + "\n"
    if args.write:
        args.write.write_text(encoded)
    elif report != json.loads((HERE / "data" / "rational" / "homogeneous-modular.json").read_bytes()):
        raise ArithmeticError("The published homogeneous relation certificate changed")
    print(encoded, end="")
