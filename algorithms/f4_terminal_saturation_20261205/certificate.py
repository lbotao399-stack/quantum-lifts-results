"""Select independent native rows and exhibit their original-coordinate minor."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from flint import nmod_mat

HERE = Path(__file__).resolve().parent
PRIME = 1009
PRIMARY = "algorithms/f4_native_checkpoint_20261204/basis_saturation/results/primary/receipt.json"
FIRST48 = "algorithms/f4_terminal_20261205/results/receipt.json"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def pinned_receipt(path, expected):
    data = path.read_bytes()
    if digest(data) != expected:
        raise ValueError(f"Invalid receipt {path}")
    return json.loads(data)


def array_from_packet(folder, item):
    data = (folder / item["file"]).read_bytes()
    if digest(data) != item.get("sha256", item.get("file_sha256")):
        raise ValueError("Stored array digest mismatch")
    raw = gzip.decompress(data)
    if digest(raw) != item["raw_sha256"]:
        raise ValueError("Raw array digest mismatch")
    return np.frombuffer(raw, dtype="<u2")


def baseline(primary_root, first48_root):
    p1, p2 = primary_root / PRIMARY, first48_root / FIRST48
    primary = pinned_receipt(p1, "156dbaa25e33689808b787caa65c88ea563a9055815da61900d0ae8257d7edc0")
    extension = pinned_receipt(p2, "a154848f18e7ea0811eaa47fbd7461d353f244b994e41dda5eb34c05a5b008f1")
    old = np.vstack([array_from_packet(p1.parent, x).reshape(-1, 1040) for x in primary["batches"]])
    old = old[primary["certificate"]["candidate_positions"]]
    rows = np.vstack((old, array_from_packet(p2.parent, extension["complete_vectors"]).reshape(48, 1040)))
    cert = extension["certificate"]
    columns = cert["functional_positions"]
    minor = rows[:, columns].astype(np.int64)
    inverse = array_from_packet(p2.parent, cert["inverse"]).reshape(591, 591).astype(np.int64)
    if not np.array_equal(minor @ inverse % PRIME, np.eye(591, dtype=np.int64)):
        raise ValueError("Baseline inverse failed")
    return rows, list(columns), inverse


def finite_matrix(matrix):
    rows, cols = matrix.shape
    entries = np.ascontiguousarray(matrix, dtype=np.uint16).ravel()
    return nmod_mat(rows, cols, memoryview(entries), PRIME)


def select(primary_root, first48_root, rows_dir):
    initial, columns, inverse = baseline(primary_root, first48_root)
    reduced_initial = (inverse @ initial.astype(np.int64)) % PRIME
    additions, pivots, echelon, attempts, chosen = [], [], [], [], []
    four_rank = len(columns)
    for kind, start, stop in (("four", 48, 192), ("six", 0, 128)):
        for row_id in range(start, stop):
            path = rows_dir / f"{kind}-{row_id:04d}.npz"
            if not path.exists():
                break
            with np.load(path, allow_pickle=False) as data:
                if int(data["candidate_id"]) != row_id or str(data["kind"]) != kind:
                    raise ValueError("Row identity mismatch")
                array = data["gradient"]
                if array.shape != (5, 4, 52) or array.dtype != np.dtype("<u2") or array.max() >= PRIME:
                    raise ValueError("Invalid gradient")
                row = array.reshape(-1).astype(np.int64)
            residual = (row - row[columns] @ reduced_initial) % PRIME
            for pivot, previous in zip(pivots, echelon):
                residual = (residual - residual[pivot] * previous) % PRIME
            nonzero = np.flatnonzero(residual)
            attempts.append([kind, row_id, bool(len(nonzero))])
            if len(nonzero):
                pivot = int(nonzero[0])
                pivots.append(pivot)
                echelon.append(residual * pow(int(residual[pivot]), -1, PRIME) % PRIME)
                additions.append(row)
                chosen.append([kind, row_id])
            rank = len(columns) + len(pivots)
            if kind == "four":
                four_rank = rank
            if rank == (701 if kind == "four" else 704):
                break
    all_rows = np.vstack([initial, *additions]).astype("<u2")
    columns.extend(pivots)
    minor = np.ascontiguousarray(all_rows[:, columns], dtype="<u2")
    determinant = int(finite_matrix(minor).det())
    if not determinant:
        raise ArithmeticError("The original-coordinate minor is singular")
    return {"initial": 591, "four_cubic_rank": four_rank, "rank": len(columns),
            "prime": PRIME, "determinant": determinant, "columns": columns,
            "added": chosen, "attempts": attempts, "minor_sha256": digest(minor.tobytes())}, minor


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("primary", "first48", "rows"):
        parser.add_argument("--" + flag, type=Path, required=True)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result, _ = select(args.primary, args.first48, args.rows)
    if args.output:
        args.output.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    print(json.dumps({k: result[k] for k in ("initial", "four_cubic_rank", "rank", "determinant", "minor_sha256")}))


if __name__ == "__main__":
    main()
