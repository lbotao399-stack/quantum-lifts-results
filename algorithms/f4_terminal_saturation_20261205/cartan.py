"""Integral Cartan row of the terminal basis, with two evaluations of every trace."""
import argparse
from collections import Counter
from functools import lru_cache
import gzip
import hashlib
from itertools import permutations, product
import json
from math import prod
from pathlib import Path
import tempfile

import numpy as np

from verify import ALGORITHMS, HERE, unpack
from certificate import PRIMARY, pinned_receipt

HEIGHTS = (4, 4, 3, 3)


def parity(perm):
    return (-1) ** sum(a > b for i, a in enumerate(perm) for b in perm[i+1:])


def determinant(matrix):
    return sum(parity(p) * prod(matrix[i][j] for i, j in enumerate(p))
               for p in permutations(range(len(matrix))))


def run(work, folder):
    rec = pinned_receipt(work / "primary" / PRIMARY,
                         "156dbaa25e33689808b787caa65c88ea563a9055815da61900d0ae8257d7edc0")
    bank_file = (work / "primary" / PRIMARY).parents[2] / "candidates.json"
    bank_raw = bank_file.read_bytes()
    if hashlib.sha256(bank_raw).hexdigest() != "a6debb642f325b42351cdbc8460f5f9aeb98031c23d7f96ca1b7e6d4c7243174":
        raise ValueError("Baseline trace recipes changed")
    bank = json.loads(bank_raw)["candidates"]
    register = json.loads((HERE / "registration.json").read_bytes())
    raw = (ALGORITHMS / "f4_resume_20261204/native26.json.gz").read_bytes()
    if hashlib.sha256(raw).hexdigest() != register["native26_sha256"]:
        raise ValueError("Native colour matrices changed")
    diagonal = [[0] * 26 for _ in range(4)]
    for m, entries in enumerate(json.loads(gzip.decompress(raw))["matrices"][:4]):
        for i, j, value in entries:
            if i != j:
                raise ValueError("The four colour generators must commute diagonally")
            diagonal[m][i] = int(value)
    gram = [[sum(a*b for a, b in zip(x, y)) for y in diagonal] for x in diagonal]
    gram3, gram4 = determinant([r[:3] for r in gram[:3]]), determinant(gram)
    if not gram3 * gram4:
        raise ArithmeticError("Cartan evaluation vanishes on the Gram representative")

    column_perms = [list(permutations(range(n))) for n in HEIGHTS]
    full = list(product(*column_perms))
    signs = np.array([prod(parity(x) for x in p) for p in full], dtype=np.int64)
    flavours = np.array([sum(p, ()) for p in full], dtype=np.int64)
    max_entry = max(abs(x) for row in diagonal for x in row)
    bound = len(full) * 26**7 * max_entry**14
    if bound >= 2**63:
        raise OverflowError("Integer trace expansion exceeds the exact array bound")
    base = 15
    coded = np.array([base**i for i in range(4)])[flavours]
    trace_lookup = np.zeros(14*base**3 + 1, dtype=np.int64)
    for a in range(15):
        for b in range(15-a):
            for c in range(15-a-b):
                for d in range(15-a-b-c):
                    value = sum(diagonal[0][i]**a * diagonal[1][i]**b *
                                diagonal[2][i]**c * diagonal[3][i]**d for i in range(26))
                    trace_lookup[a+base*b+base**2*c+base**3*d] = value
    @lru_cache(None)
    def ordinary_trace(word):
        return sum(prod(diagonal[j][i] for j in word) for i in range(26))

    columns = [g for g, n in enumerate(HEIGHTS) for _ in range(n)]
    values, symmetry_zeros = [], 0
    for number in rec["certificate"]["candidate_ids"]:
        row = bank[number]
        if row["kind"] == "gram_determinant_product":
            values.append(gram3 * gram4)
            continue
        words = [[s[0] for s in trace] for trace in row["traces"]]
        summands = signs.copy()
        for word in words:
            summands *= trace_lookup[coded[:, word].sum(axis=1)]
        value = int(summands.sum())
        if any(len(set(columns[s] for s in w)) < len(w) for w in words):
            # Pair each term with the transposition within one commuting trace.
            independent = 0
            symmetry_zeros += 1
        else:
            # Literal colour traces and individual permutation signs with Python integers.
            independent = 0
            for assignment in full:
                labels = sum(assignment, ())
                independent += prod(parity(x) for x in assignment) * prod(
                    ordinary_trace(tuple(sorted(labels[s] for s in w))) for w in words)
        if independent != value:
            raise ArithmeticError(f"Independent Cartan evaluations differ for recipe {number}")
        values.append(value)
    cert = json.loads((folder / "minor.json").read_bytes())
    # Each of the next 48 and every selected new graph contains [X_i,X_j].
    if len(values) != 543 or len(cert["added"]) != 113:
        raise ValueError("Unexpected basis order")
    values.extend([0] * (48 + len(cert["added"])))
    return {"dimension": len(values), "matrix": gram, "gram_determinants": [gram3, gram4],
            "integer_summand_bound": bound, "epsilon_tuples_per_trace": len(full),
            "commuting_transposition_zeros": symmetry_zeros,
            "commutator_graph_zeros": 48 + len(cert["added"]),
            "nonzero_entries_zero_based": [[i, v] for i, v in enumerate(values) if v],
            "row": values}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive-root", type=Path)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root = args.archive_root or Path(tmp)
        if not args.archive_root:
            unpack(root)
        result = run(root, HERE / "data")
    if args.write:
        args.write.write_text(json.dumps(result, indent=2) + "\n")
    else:
        if result != json.loads((HERE / "data/cartan.json").read_bytes()):
            raise ValueError("Stored Cartan row differs from reconstruction")
    print(json.dumps({k: v for k, v in result.items() if k != "row"}))


if __name__ == "__main__":
    main()
