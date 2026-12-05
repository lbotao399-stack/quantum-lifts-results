"""Sparse modular rank and an original-coordinate nonzero-minor certificate.

The complete row/word map is preserved.  Each exact Schur pivot removes one
row and column.  Any remaining core is handled by the repository's FLINT
rank-minor routine.  A modular nonzero minor is a rational rank lower bound;
this module never promotes modular vanishing to characteristic-zero vanishing.
"""
from __future__ import annotations

from collections import defaultdict
import hashlib
import math
import operator
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

import numpy as np
from flint import fmpz

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native


def executable(directory):
    source = HERE / "sparse_schur.cpp"
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    output = Path(directory) / ("sparse_schur_" + digest[:16])
    if not output.exists():
        subprocess.run(["c++", "-O3", "-std=c++17", str(source), "-o", str(output)], check=True)
    return output


def support_components(rows):
    """Exact bipartite support decomposition, with native source indices intact."""
    parent = list(range(len(rows)))
    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    first = {}
    for i, row in enumerate(rows):
        for word, value in row.items():
            if not value:
                continue
            if word in first:
                a, b = find(i), find(first[word])
                if a != b:
                    parent[a] = b
            else:
                first[word] = i
    groups = defaultdict(list)
    for i, row in enumerate(rows):
        if any(row.values()):
            groups[find(i)].append(i)
    return sorted(groups.values(), key=lambda group: group[0])


def schur_minor(matrix, prime, binary, directory, max_update_work=0):
    """Process one whole support component; return an original-index minor."""
    prime = operator.index(prime)
    max_update_work = operator.index(max_update_work)
    if not 2 <= prime <= 2**31-1 or not fmpz(prime).is_prime():
        raise ValueError("A certified prime at most 2**31-1 is required.")
    if max_update_work < 0:
        raise ValueError("The work cap must be nonnegative; zero means unlimited.")
    if matrix.format != 'csr' or matrix.dtype.kind not in 'iu':
        raise TypeError("The Schur kernel requires a CSR matrix of integer coefficients.")
    if matrix.nnz * (prime-1) >= 2**63:
        raise ValueError("Duplicate-entry reduction exceeds the signed-int64 sum bound.")
    matrix = matrix.copy()
    # Reduce raw entries BEFORE sparse duplicate summation.  A narrow signed
    # dtype cannot hold residues, and uint64 values can exceed int64's range.
    if matrix.dtype.kind == 'u':
        matrix.data = (matrix.data.astype(np.uint64, copy=False) % np.uint64(prime)).astype(np.int64)
    else:
        matrix.data = matrix.data.astype(np.int64, copy=False) % prime
    matrix.sum_duplicates()
    matrix.data %= prime
    matrix.eliminate_zeros()
    input_path, output_path = Path(directory) / "input.bin", Path(directory) / "output.bin"
    with input_path.open("wb") as output:
        output.write(struct.pack("<QQQQ", *matrix.shape, matrix.nnz, prime))
        for r in range(matrix.shape[0]):
            start, end = matrix.indptr[r:r + 2]
            output.write(struct.pack("<Q", end-start))
            if end > start:
                values = np.empty((end-start, 2), dtype="<u4")
                values[:, 0] = matrix.indices[start:end]
                values[:, 1] = matrix.data[start:end]
                output.write(values.tobytes())
    subprocess.run([str(binary), str(input_path), str(output_path), str(max_update_work)], check=True)
    with output_path.open("rb") as source:
        count, live, residual_nnz, peak, updates = struct.unpack("<QQQQQ", source.read(40))
        selected_rows, selected_columns, factors = [], [], []
        for _ in range(count):
            r, c, value = struct.unpack("<QQQ", source.read(24))
            selected_rows.append(r); selected_columns.append(c); factors.append(value)
        remaining_rows, remaining = [], []
        for _ in range(live):
            r, size = struct.unpack("<QQ", source.read(16))
            values = np.frombuffer(source.read(8*size), dtype="<u4").reshape(-1, 2).copy()
            remaining_rows.append(r); remaining.append(values)
        assert not source.read(1)
    core_columns = sorted({int(c) for row in remaining for c in row[:, 0]})
    positions = {c: i for i, c in enumerate(core_columns)}
    core = np.zeros((live, len(core_columns)), dtype=np.int64)
    for i, row in enumerate(remaining):
        for c, value in row:
            core[i, positions[int(c)]] = int(value)
    info = native.rank_minor(core, prime)
    selected_rows.extend(remaining_rows[i] for i in info["rows"])
    selected_columns.extend(core_columns[i] for i in info["columns"])
    determinant = math.prod(factors) % prime * info["determinant"] % prime
    assert determinant
    return {"rank": len(selected_rows), "rows": selected_rows, "columns": selected_columns,
            "determinant": determinant, "sparse_pivots": count,
            "core_rows": live, "core_columns": len(core_columns), "core_rank": info["rank"],
            "dense_entries_initialized": int(core.size), "peak_sparse_entries": peak,
            "residual_sparse_entries": residual_nnz, "schur_updates": updates}


def formal_rank(rows, prime, *, workdir=None, max_update_work=0):
    """Drop-in rank/minor output plus sparse-work diagnostics; no rows are omitted."""
    prime = operator.index(prime)
    if not 2 <= prime <= 2**31-1 or not fmpz(prime).is_prime():
        raise ValueError("A certified prime at most 2**31-1 is required.")
    max_update_work = operator.index(max_update_work)
    if max_update_work < 0:
        raise ValueError("The work cap must be nonnegative; zero means unlimited.")
    for row in rows:
        for value in row.values():
            operator.index(value)  # Reject fractions/floats before native int() can truncate.
    matrix, words = native.sparse_matrix(rows)
    with tempfile.TemporaryDirectory(prefix="native-sparse-rank-", dir=workdir) as scratch:
        binary = executable(HERE if workdir is None else workdir)
        records, selected_rows, selected_columns, determinants = [], [], [], []
        word_ids = {word: i for i, word in enumerate(words)}
        for source in support_components(rows):
            columns = sorted({word_ids[word] for i in source for word, value in rows[i].items() if value})
            block = matrix[np.ix_(source, columns)]
            record = schur_minor(block, prime, binary, scratch, max_update_work)
            selected_rows.extend(source[i] for i in record["rows"])
            selected_columns.extend(columns[i] for i in record["columns"])
            determinants.append(record["determinant"])
            records.append({"rows": len(source), "columns": len(columns),
                            **{k:v for k,v in record.items() if k not in ("rows", "columns")}})
    return {"rank": len(selected_rows), "rows": selected_rows, "columns": selected_columns,
            "determinant": math.prod(determinants) % prime, "components": records,
            "dense_entries_initialized": sum(r["dense_entries_initialized"] for r in records),
            "sparse_pivots": sum(r["sparse_pivots"] for r in records),
            "schur_updates": sum(r["schur_updates"] for r in records)}, matrix, words
