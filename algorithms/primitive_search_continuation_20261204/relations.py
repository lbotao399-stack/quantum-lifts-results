#!/usr/bin/env python3
"""Construct every Sp4 finite trace identity in complete native jet blocks.

Each complete highest-weight block is saturated to its independent character
dimension. Rational relations are accepted only after bounded-CRT exact zero
checks on that injective frame. All native coefficients remain unchanged.
"""
from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path
import pickle
import resource
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native
import sp3_blocks as blocks
from sp3 import (BASE_PRIME, certify_zero, crt_extend, primes,
                 reconstruct_rows, relation_residues)


def log(event, **data):
    print(json.dumps(dict(event=event, **data)), flush=True)


def relations(rows, table, frame, length, output):
    residue, free = relation_residues(table, frame["minor_rows"], BASE_PRIME)
    accumulated, modulus = residue, BASE_PRIME
    failures, moduli = [], []
    for prime in primes():
        if prime != BASE_PRIME:
            library = native.library(output, 8, prime)
            table = native.evaluate(rows, frame["degree"], frame["alphabet"],
                                    frame["samples"], 4, prime, library)
            update, _ = relation_residues(table, frame["minor_rows"], prime, free)
            accumulated, modulus = crt_extend(accumulated, modulus, update, prime)
        moduli.append(prime)
        try:
            coefficients = reconstruct_rows(accumulated, modulus)
        except ValueError as error:
            failures.append(dict(modulus=modulus, reason=str(error)))
            continue
        polynomials = [native.combine(rows, row) for row in coefficients]
        proof = certify_zero(polynomials, 4, length, frame["degree"], frame, output,
                             label="complete finite Sp4 trace identities")
        if not proof["passed"]:
            failures.append(proof)
            continue
        assert all(coefficients[i].get(free[j], 0) == int(i == j)
                   for i in range(len(free)) for j in range(len(free)))
        proof.update(reconstruction_primes=moduli, failed_reconstructions=failures,
                     formal_dimension=len(rows), relation_dimension=len(free),
                     independent_free_rows=free)
        return coefficients, polynomials, proof
    raise AssertionError("unreachable")


def run(work, output, length, selected_blocks):
    output.mkdir(parents=True, exist_ok=True)
    data = pickle.loads(gzip.decompress((work/f"formal-Y{length}.pkl.gz").read_bytes()))
    started = time.monotonic_ns()
    dimensions = blocks.dimensions(tuple(data["weight"]), length, 4, native)
    assert set(dimensions) == set(data["groups"])
    library = native.library(output, 8, BASE_PRIME)
    for number, (key, ids) in enumerate(sorted(data["groups"].items())):
        if selected_blocks is not None and number not in selected_blocks:
            continue
        target = output / f"relations-Y{length}-block{number}.pkl.gz"
        if target.exists():
            log("retained_complete_block", length=length, block=number,
                sha256=native.sha256(target))
            continue
        block_started, cpu = time.monotonic_ns(), time.process_time_ns()
        rows = [data["rows"][i] for i in ids]
        dimension = dimensions[key]
        assert dimension <= len(rows)
        alphabet = sorted({letter for row in rows for word in row
                           for trace in word for letter in trace})
        log("constructing_frame", length=length, block=number,
            formal_dimension=len(rows), character_dimension=dimension,
            relation_dimension=len(rows)-dimension)
        table, frame = native.character_frame(rows, dimension, data["degree"],
                                               alphabet, 4, BASE_PRIME, library,
                                               2026120419 + 4099*length + 104729*number)
        log("complete_frame", length=length, block=number,
            determinant=frame["determinant"], elapsed_ns=time.monotonic_ns()-block_started)
        coefficients, polynomials, proof = relations(rows, table, frame, length, output)
        payload = dict(length=length, block=number, skeleton=key, degree=data["degree"],
                       source_indices=ids, coefficients=coefficients,
                       polynomials=polynomials, frame=frame, proof=proof)
        target.write_bytes(gzip.compress(pickle.dumps(payload, protocol=5), mtime=0))
        record = dict(passed=True, length=length, block=number,
                      formal_dimension=len(rows), character_dimension=dimension,
                      complete_relation_dimension=len(polynomials),
                      relation_terms=sum(map(len, polynomials)), proof=proof,
                      elapsed_ns=time.monotonic_ns()-block_started,
                      cpu_ns=time.process_time_ns()-cpu,
                      max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      checkpoint_sha256=native.sha256(target),
                      formal_source_sha256=native.sha256(work/f"formal-Y{length}.pkl.gz"),
                      code_sha256=native.sha256(__file__),
                      cohomology_or_primitive_claim=False)
        native.save_json(output/f"relations-Y{length}-block{number}.json", record)
        log("complete_exact_relation_block", **record)
    log("selected_blocks_complete", length=length, elapsed_ns=time.monotonic_ns()-started)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--length", type=int, required=True, choices=[10,11,12,13])
    parser.add_argument("--blocks", type=int, nargs="+")
    args = parser.parse_args()
    run(args.work, args.output, args.length, args.blocks)
