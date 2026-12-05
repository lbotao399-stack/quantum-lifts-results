#!/usr/bin/env python3
"""Exact degree-coupling audit of already generated complete native packets."""
from __future__ import annotations

import argparse
from collections import Counter
import gzip
import hashlib
import json
import math
from pathlib import Path
import resource
import sys
import time

from flint import fmpq_mat, fmpz_mat
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    path = Path(path)
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes())


def independent_rows(matrix):
    reduced, rank = fmpq_mat(matrix.T.tolist()).rref()
    columns, column = [], 0
    for row in range(rank):
        while not reduced[row, column]:
            column += 1
        columns.append(column)
        column += 1
    assert len(columns) == int(fmpz_mat(matrix.tolist()).rank())
    return columns


def audit(directory):
    directory = Path(directory)
    certificate = read(directory / "finite_certificate.json")
    formal = read(directory / "formal_complex.json.gz")
    receipt = read(directory / "receipt.json")
    for name in ("finite_certificate.json", "formal_complex.json.gz", "stable_image_rank.json"):
        assert digest(directory / name) == receipt["output_sha256"][name]
    source_length = certificate["source_length"]
    degrees = formal["basis_degrees"][str(source_length)]
    images = [{native.decoded(word): int(value) for value, word in row}
              for row in formal["outgoing"]]
    source = [{native.decoded(word): int(value) for value, word in row}
              for row in formal["bases"][str(source_length)]]
    assert len(degrees) == len(images) == len(source)
    assert all({native.nferm(word) for word in row} == {degree}
               for row, degree in zip(source, degrees))
    matrix, words = native.sparse_matrix(images)
    array = matrix.toarray()
    joint_rank = int(fmpz_mat(array.tolist()).rank())
    assert joint_rank == certificate["stable_image_rank_over_Q"]
    blocks, chosen = [], []
    for degree in sorted(set(degrees)):
        indices = [index for index, value in enumerate(degrees) if value == degree]
        basis = independent_rows(array[indices])
        selected = [indices[index] for index in basis]
        chosen.extend(selected)
        blocks.append({"source_degree": degree, "source_dimension": len(indices),
            "image_rank_over_Q": len(selected), "independent_source_rows": selected,
            "outgoing_degrees": sorted({native.nferm(word) for index in indices
                                         for word in images[index]})})
    separate_rank_sum = sum(block["image_rank_over_Q"] for block in blocks)
    excess = separate_rank_sum - joint_rank
    assert excess >= 0
    witnesses = []
    if excess:
        kernel, dimension = fmpz_mat(array[chosen].T.tolist()).nullspace()
        assert dimension == excess
        for column in range(dimension):
            raw = {chosen[i]: int(kernel[i, column]) for i in range(len(chosen))
                   if kernel[i, column]}
            divisor = math.gcd(*raw.values())
            if next(iter(raw.values())) < 0:
                divisor = -divisor
            coefficients = {index: value // divisor for index, value in raw.items()}
            assert not native.combine(images, coefficients)
            parts = []
            for block in blocks:
                degree = block["source_degree"]
                subset = {i: value for i, value in coefficients.items() if degrees[i] == degree}
                partial = native.combine(images, subset)
                parts.append({"source_degree": degree,
                    "source_coefficients": [[i, value] for i, value in sorted(subset.items())],
                    "partial_Q0_literal_terms": len(partial),
                    "partial_Q0_nonzero": bool(partial)})
            assert sum(part["partial_Q0_nonzero"] for part in parts) >= 2
            witnesses.append({"parts": parts, "full_literal_Q0_is_zero": True})
            # One full explicit cancellation is enough; the exact rank equality
            # already certifies the dimension of the entire relation space.
            break
    finite_lower = certificate.get("finite_image_rank_lower_bound",
                                    certificate.get("finite_image_rank_over_Q"))
    finite_injective = finite_lower == joint_rank
    return {"task": directory.name, "group": certificate["group"],
        "rank": certificate["rank"], "weight": certificate["weight"],
        "source_length": source_length,
        "input_sha256": {name: digest(directory / name) for name in
            ("finite_certificate.json", "formal_complex.json.gz", "stable_image_rank.json", "receipt.json")},
        "source_degree_blocks": blocks, "joint_image_rank_over_Q": joint_rank,
        "separate_image_rank_sum": separate_rank_sum,
        "relations_between_independent_degree_images": excess,
        "two_degree_intersection_dimension": excess if len(blocks) == 2 else None,
        "finite_specialization_injective_on_complete_stable_image": finite_injective,
        "finite_degree_image_ranks_equal_stable_ranks": finite_injective,
        "finite_two_degree_intersection_dimension": excess if finite_injective and len(blocks) == 2 else None,
        "explicit_literal_cancellation": witnesses,
        "proof": "Independent exact rational row reductions find bases for each degree image. Exact rank of their joint image gives the full relation-space dimension. The displayed integer combination has zero complete literal Q0 but at least two nonzero degree contributions. A finite-image minor saturating the full rational stable-image rank proves specialization injective on that image, so all stated finite degree/intersection ranks agree.",
        "new_fortuitous_or_primitive_claim": None,
        "rank_implementation": "FLINT exact fmpq row reductions and fmpz ranks/nullspace; sparse GMP constructor not used"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet", type=Path, nargs="+", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    start, cpu = time.monotonic_ns(), time.process_time_ns()
    records = [audit(path) for path in args.packet]
    result = {"schema": "complete-native-degree-coupling-audit-v1", "passed": True,
        "records": records, "code_sha256": digest(__file__),
        "wall_ns": time.monotonic_ns() - start,
        "parent_cpu_ns": time.process_time_ns() - cpu,
        "peak_parent_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    args.output.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(json.dumps({"passed": True, "tasks": len(records),
        "coupling_dimensions": [record["relations_between_independent_degree_images"] for record in records]}))


if __name__ == "__main__":
    main()
