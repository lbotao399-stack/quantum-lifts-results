#!/usr/bin/env python3
"""Synthetic exact controls and optional replay of the accepted Sp3 packet.

This is not a fresh candidate-free sector run and supplies no new score.
The optional replay reconstructs cohomology from the complete generated
spaces/maps, then compares with the independently checked direct result.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import random
import time

from flint import fmpq_mat

from exact_linear import (apply, cohomology, entries, export_record, import_vectors,
                          matrix, pairing, row_entries)
from identity_cohomology import complete_identity_cohomology


def quotient_projection(relations, dimension):
    if not relations:
        return [], [], list(range(dimension)), [{i: Fraction(1)} for i in range(dimension)]
    reduced, rank = matrix(relations, dimension).transpose().rref()
    identities = row_entries(reduced, rank)
    free = [min(vector) for vector in identities]
    basis = sorted(set(range(dimension)) - set(free))
    position = {index: j for j, index in enumerate(basis)}
    projection = [{} for _ in range(dimension)]
    for index, j in position.items():
        projection[index] = {j: Fraction(1)}
    for index, vector in zip(free, identities):
        projection[index] = {position[k]: -value for k, value in vector.items() if k != index}
    return identities, free, basis, projection


def check_case(incoming, outgoing, centre_relations, target_relations, dimension, target_dimension):
    formal = cohomology(incoming, outgoing, dimension, target_dimension)
    centre_relations, _, centre_basis, centre_projection = quotient_projection(centre_relations, dimension)
    target_relations, target_free, target_basis, target_projection = quotient_projection(target_relations, target_dimension)
    assert all(not apply(target_projection, apply(outgoing, vector)) for vector in centre_relations)
    finite_incoming = [apply(centre_projection, vector) for vector in incoming]
    finite_outgoing = [apply(target_projection, outgoing[index]) for index in centre_basis]
    direct = cohomology(finite_incoming, finite_outgoing, len(centre_basis), len(target_basis))
    result, fortuity = complete_identity_cohomology(
        formal_incoming=incoming, formal_outgoing=outgoing, formal_h=formal,
        centre_projection=centre_projection, centre_basis_indices=centre_basis,
        centre_relations=centre_relations, target_relations=target_relations, target_free=target_free,
        finite_incoming=finite_incoming, finite_outgoing=finite_outgoing,
        centre_dimension=len(centre_basis), target_dimension=len(target_basis))
    assert result["dimension"] == direct["dimension"]
    assert result["incoming_rank"] == direct["incoming_rank"]
    assert result["outgoing_rank"] == direct["outgoing_rank"]
    transition = [[pairing(dual, vector) for vector in result["representatives"]]
                  for dual in direct["duals"]]
    if transition:
        assert fmpq_mat([[str(value) for value in row] for row in transition]).det()
    return {"formal_H": formal["dimension"], "finite_H": result["dimension"],
            "formal_image": fortuity["formal_image_dimension"], "fortuity": fortuity["dimension"]}


def synthetic():
    cases = [
        ([], [{}, {}], [], [], 2, 0),
        ([{0: 1}], [{}, {}, {0: 1}, {1: 1}, {}], [{1: 1}], [{0: 1}], 5, 2),
        ([], [{0: 1}, {1: 1}, {}], [{0: 1, 2: 1}], [{0: 1}, {1: 1}], 3, 2),
        ([{0: 1}], [{}, {}, {0: 1}, {1: 1}, {2: 1}, {}],
         [{0: 1, 1: 1}, {2: 1, 5: 1}], [{0: 1}, {1: 1, 3: 1}, {2: 1}], 6, 4),
    ]
    results = [check_case(*case) for case in cases]
    assert results == [
        {"formal_H": 2, "finite_H": 2, "formal_image": 2, "fortuity": 0},
        {"formal_H": 2, "finite_H": 2, "formal_image": 1, "fortuity": 1},
        {"formal_H": 1, "finite_H": 2, "formal_image": 1, "fortuity": 1},
        {"formal_H": 2, "finite_H": 2, "formal_image": 1, "fortuity": 1},
    ]
    # Mix every ambient coordinate by independent exact unimodular changes.
    # The identities then overlap boundaries, stable classes and noncycles;
    # no coordinate-aligned special-case assumption can pass these controls.
    base = cases[-1]
    incoming, outgoing, centre_relations, target_relations, dimension, target_dimension = base
    for seed in range(12):
        rng = random.Random(20261204 + seed)
        changes = []
        for size in (dimension, target_dimension):
            change = fmpq_mat(size, size)
            for i in range(size):
                change[i, i] = 1
            for _ in range(4 * size):
                i, j = rng.sample(range(size), 2)
                coefficient = rng.choice((-2, -1, 1, 2))
                for k in range(size):
                    change[i, k] += coefficient * change[j, k]
            assert change.det() == 1
            changes.append(change)
        centre_change, target_change = changes
        transformed = (
            entries(centre_change * matrix(incoming, dimension)),
            entries(target_change * matrix(outgoing, target_dimension) * centre_change.inv()),
            entries(centre_change * matrix(centre_relations, dimension)),
            entries(target_change * matrix(target_relations, target_dimension)),
            dimension, target_dimension)
        results.append(check_case(*transformed))
        assert results[-1] == results[3]
    return {"passed": True, "cases": len(results), "results": results,
            "nonzero_formal_cohomology_retained": True,
            "closed_identity_formal_images_quotiented": True,
            "nonclosed_identity_dual_corrections_tested": True,
            "target_identities_outside_formal_image_tested": True,
            "no_native_sector_evaluated": True}


def load(path):
    data = Path(path).read_bytes()
    return json.loads(gzip.decompress(data) if str(path).endswith(".gz") else data)


def import_cohomology(record):
    vectors = {"kernel", "boundary_basis", "representatives", "duals"}
    return {key: import_vectors(value) if key in vectors else value for key, value in record.items()}


def accepted_sp3_control(workdir, output):
    workdir, output = Path(workdir), Path(output)
    receipt = load(workdir / "receipt.json")
    assert receipt["rank"] == 3 and receipt["weight"] == [3, 3, 5, 0, 0] and receipt["length"] == 9
    assert load(workdir / "verification.json")["passed"]
    for name, expected in receipt["output_sha256"].items():
        assert hashlib.sha256((workdir / name).read_bytes()).hexdigest() == expected
    maps, old = load(workdir / "differentials.json.gz"), load(workdir / "cohomology.json.gz")
    centre, target = load(workdir / "space_9.json.gz"), load(workdir / "space_10.json.gz")
    start_wall, start_cpu = time.monotonic_ns(), time.process_time_ns()
    result, quotient = complete_identity_cohomology(
        formal_incoming=import_vectors(maps["formal"]["8"]),
        formal_outgoing=import_vectors(maps["formal"]["9"]), formal_h=import_cohomology(old["formal"]),
        centre_projection=import_vectors(centre["projection"]),
        centre_basis_indices=centre["finite_basis_indices"], centre_relations=import_vectors(centre["relations"]),
        target_relations=import_vectors(target["relations"]),
        target_free=target["relation_proof"]["independent_free_rows"],
        finite_incoming=import_vectors(maps["finite"]["8"]), finite_outgoing=import_vectors(maps["finite"]["9"]),
        centre_dimension=centre["dimension"], target_dimension=target["dimension"])
    elapsed_wall, elapsed_cpu = time.monotonic_ns() - start_wall, time.process_time_ns() - start_cpu
    assert result["dimension"] == old["finite"]["dimension"] == 1
    assert result["incoming_rank"] == old["finite"]["incoming_rank"] == 1607
    assert result["outgoing_rank"] == old["finite"]["outgoing_rank"] == 1081
    assert quotient["dimension"] == old["fortuity"]["dimension"] == 1
    old_dual = import_vectors(old["finite"]["duals"])[0]
    pairing_with_old = pairing(old_dual, result["representatives"][0])
    assert pairing_with_old
    record = {"passed": True, "scope": "Optional component replay of the freshly generated, accepted Sp3 control; not a fresh native run or performance claim.",
              "rank": 3, "weight": receipt["weight"], "length": 9,
              "input_output_hashes": receipt["output_sha256"],
              "finite": export_record(result), "fortuity": export_record(quotient),
              "old_complete_dual_pairing": str(pairing_with_old),
              "component_wall_ns": elapsed_wall, "component_process_cpu_ns": elapsed_cpu,
              "code_sha256": {name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                              for name in ("identity_cohomology.py", "verify_identity_cohomology.py", "exact_linear.py")}}
    raw = (json.dumps(record, sort_keys=True, separators=(",", ":")) + "\n").encode()
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_bytes(gzip.compress(raw, mtime=0) if output.suffix == ".gz" else raw)
    return {key: record[key] for key in ("passed", "component_wall_ns", "component_process_cpu_ns", "old_complete_dual_pairing")}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--accepted-sp3-workdir", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    print(json.dumps(synthetic(), sort_keys=True), flush=True)
    if args.accepted_sp3_workdir:
        assert args.output is not None
        print(json.dumps(accepted_sp3_control(args.accepted_sp3_workdir, args.output), sort_keys=True), flush=True)
