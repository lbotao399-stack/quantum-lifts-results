#!/usr/bin/env python3
"""Decisive certificate checks for the charge-generic Sp classical engine.

The native differential is rebuilt using the independently written literal
Taylor/symplectic-reversal implementation from the accepted Sp3 verifier.
The cohomology proof uses rank minors, all kernel vectors and all primal/dual
pairings, rather than replaying the producer's cohomology elimination.
"""
from __future__ import annotations

from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import time

from flint import nmod_mat

from exact_linear import apply, import_vectors, pairing
from native_space import BASE_PRIME, certify_zero, evaluate, key_of, native, primes, verify_frame_backend
from sp3_verify import canonical_literal, q_literal, raising_literal


def load(path):
    path = Path(path)
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def decode_rows(rows):
    return [{native.decoded(word): Fraction(coefficient) for coefficient, word in row}
            for row in rows]


def rank_lower(columns, nrows):
    if not columns or not nrows:
        return 0
    for prime in primes():
        if any(Fraction(value).denominator % prime == 0 for vector in columns for value in vector.values()):
            continue
        result = nmod_mat(nrows, len(columns), prime)
        for j, vector in enumerate(columns):
            for i, value in vector.items():
                rational = Fraction(value)
                result[i, j] = rational.numerator * pow(rational.denominator, -1, prime) % prime
        return result.rank()
    raise AssertionError("unreachable")


def check_cohomology(record, incoming, outgoing, dimension, target_dimension):
    assert len(outgoing) == dimension
    assert all(not apply(outgoing, vector) for vector in incoming)
    cycles = import_vectors(record["kernel"])
    assert all(not apply(outgoing, vector) for vector in cycles)
    selected_boundary_basis = record.get("boundary_basis_kind") == "selected incoming columns"
    if not selected_boundary_basis:
        free = record["kernel_certificate"]["free"]
        assert len(cycles) == len(free)
        assert all(vector.get(index, 0) == int(i == j)
                   for i, vector in enumerate(cycles) for j, index in enumerate(free))
    rout = rank_lower(outgoing, target_dimension)
    assert rout == record["outgoing_rank"] == dimension - len(cycles)
    boundaries = import_vectors(record["boundary_basis"])
    if selected_boundary_basis:
        indices = record["boundary_source_indices"]
        assert boundaries == [incoming[index] for index in indices]
        rin = rank_lower(boundaries, dimension)
    else:
        pivots = record["boundary_pivots"]
        assert len(boundaries) == len(pivots)
        assert all(vector.get(index, 0) == int(i == j)
                   for i, vector in enumerate(boundaries) for j, index in enumerate(pivots))
        for vector in incoming:
            coordinates = {i: vector.get(pivot, 0) for i, pivot in enumerate(pivots) if vector.get(pivot, 0)}
            assert apply(boundaries, coordinates) == vector
        rin = rank_lower(incoming, dimension)
    assert rin == len(boundaries) == record["incoming_rank"]
    representatives, duals = import_vectors(record["representatives"]), import_vectors(record["duals"])
    assert len(representatives) == len(duals) == record["dimension"] == dimension - rin - rout
    if selected_boundary_basis:
        assert cycles == boundaries + representatives
    assert all(not apply(outgoing, vector) for vector in representatives)
    for i, dual in enumerate(duals):
        assert all(not pairing(dual, vector) for vector in incoming)
        assert [pairing(dual, vector) for vector in representatives] == [
            int(i == j) for j in range(len(representatives))]
    return representatives, duals


def verify(workdir):
    start = time.monotonic_ns()
    workdir = Path(workdir).resolve()
    receipt = load(workdir / "receipt.json")
    assert receipt["passed"] and receipt["group"] == "Sp" and receipt["rank"] >= 2
    assert receipt["stable_acyclicity_assumed"] is False
    for name, expected in receipt["output_sha256"].items():
        path = workdir / name
        assert path.parent == workdir
        assert hashlib.sha256(path.read_bytes()).hexdigest() == expected
    for record in receipt["source_only_inputs"]:
        path = (native.ROOT / record["path"]).resolve()
        assert path.is_relative_to(native.ROOT)
        assert native.sha256(path) == record["sha256"]
    length, weight, rank = receipt["length"], tuple(receipt["weight"]), receipt["rank"]
    full_weight_space = receipt.get("full_weight_space", False)
    if full_weight_space:
        from weight_space import formal_weight_rows, weight_characters
    assert receipt["all_adjacent_lengths"] == [length - 1, length, length + 1]
    spaces, rows, projections, finite_rows = {}, {}, {}, {}
    native_coordinates = zero_coordinates = word_checks = 0
    for degree_length in receipt["all_adjacent_lengths"]:
        data = load(workdir / f"space_{degree_length}.json.gz")
        spaces[degree_length] = data
        assert data.get("full_weight_space", False) == full_weight_space
        assert data["rank"] == rank and data["weight"] == list(weight) and data["length"] == degree_length
        rows[degree_length] = decode_rows(data["formal_rows"])
        generated, generation = (formal_weight_rows(weight, degree_length) if full_weight_space
                                 else native.highest_weights(weight, degree_length))
        expected = [row for degree in sorted(generated) for row in generated[degree]]
        assert rows[degree_length] == expected and generation == data["generation"]
        for row in rows[degree_length]:
            for word in row:
                assert canonical_literal(word) == (1, word)
                assert sum(map(len, word)) == degree_length
                word_checks += 1
            if not full_weight_space:
                assert all(not raising_literal(row, operator) for operator in (1, 2, 3))
        dimension = sum((weight_characters(weight, degree_length, rank)[1] if full_weight_space
                         else native.dimensions(weight, degree_length, rank)).values())
        assert dimension == data["dimension"] == data["frame"]["dimension"]
        frame = data["frame"]
        verify_frame_backend(frame.get("backend"))
        covered = []
        for block in frame["blocks"]:
            covered.extend(block["source_indices"])
            key = block["degree"], tuple(tuple(pair) for pair in block["skeleton"])
            assert all(key_of(word) == key for index in block["source_indices"]
                       for word in rows[degree_length][index])
        assert sorted(covered) == list(range(len(rows[degree_length])))
        values = evaluate(rows[degree_length], frame, BASE_PRIME, workdir, controls=True)
        basis = data["finite_basis_indices"]
        assert basis == frame["minor_rows"] and len(basis) == dimension
        if dimension:
            determinant = int(nmod_mat(values[basis].tolist(), BASE_PRIME).det())
            assert determinant == frame["determinant"] and determinant
        native_coordinates += int(values.size)
        relations = import_vectors(data["relations"])
        free = data["relation_proof"]["independent_free_rows"]
        assert len(relations) == len(rows[degree_length]) - dimension == len(free)
        assert all(vector.get(index, 0) == int(i == j)
                   for i, vector in enumerate(relations) for j, index in enumerate(free))
        relation_polynomials = [native.combine(rows[degree_length], vector) for vector in relations]
        proof = certify_zero(relation_polynomials, frame, workdir)
        assert proof["passed"]
        assert proof["integer_absolute_bound"] == data["relation_proof"]["integer_absolute_bound"]
        zero_coordinates += sum(item["zero_coordinates"] for item in proof["checks"])
        projection = import_vectors(data["projection"])
        assert len(projection) == len(rows[degree_length])
        assert [projection[index] for index in basis] == [{i: Fraction(1)} for i in range(dimension)]
        assert all(not apply(projection, vector) for vector in relations)
        projections[degree_length] = projection
        finite_rows[degree_length] = [rows[degree_length][index] for index in basis]
        print(json.dumps({"verification_stage": "full native space", "length": degree_length,
                          "dimension": dimension, "all_relations": len(relations)}), flush=True)
    maps = load(workdir / "differentials.json.gz")
    formal_maps = {int(key): import_vectors(value) for key, value in maps["formal"].items()}
    finite_maps = {int(key): import_vectors(value) for key, value in maps["finite"].items()}
    literal_count = 0
    for source_length in (length - 1, length):
        images = decode_rows(maps["literal_images"][str(source_length)])
        assert len(images) == len(rows[source_length]) == len(formal_maps[source_length])
        for row, image, coordinates in zip(rows[source_length], images, formal_maps[source_length]):
            assert q_literal(row) == image
            assert not q_literal(image)
            assert native.combine(rows[source_length + 1], coordinates) == image
            literal_count += 1
        quotient = [apply(projections[source_length + 1], vector) for vector in formal_maps[source_length]]
        assert len(finite_maps[source_length]) == spaces[source_length]["dimension"]
        assert all(apply(finite_maps[source_length], projections[source_length][index]) == vector
                   for index, vector in enumerate(quotient))
    cohom = load(workdir / "cohomology.json.gz")
    formal_reps, _ = check_cohomology(cohom["formal"], formal_maps[length - 1], formal_maps[length],
                                    len(rows[length]), len(rows[length + 1]))
    finite_reps, finite_duals = check_cohomology(cohom["finite"], finite_maps[length - 1], finite_maps[length],
                                              len(finite_rows[length]), len(finite_rows[length + 1]))
    images = [apply(projections[length], vector) for vector in formal_reps]
    classes = [{i: value for i, dual in enumerate(finite_duals) if (value := pairing(dual, vector))}
               for vector in images]
    fortuity = cohom["fortuity"]
    assert import_vectors(fortuity["formal_image_vectors"]) == images
    assert import_vectors(fortuity["formal_image_classes"]) == classes
    image_rank = rank_lower(classes, len(finite_reps))
    assert image_rank == fortuity["formal_image_dimension"]
    representatives, duals = import_vectors(fortuity["representatives"]), import_vectors(fortuity["duals"])
    assert len(representatives) == len(duals) == fortuity["dimension"] == len(finite_reps) - image_rank
    assert all(not apply(finite_maps[length], vector) for vector in representatives)
    for i, dual in enumerate(duals):
        assert all(not pairing(dual, vector) for vector in finite_maps[length - 1] + images)
        assert [pairing(dual, vector) for vector in representatives] == [
            int(i == j) for j in range(len(representatives))]
    assert decode_rows(cohom["native_cohomology_representatives"]) == [
        native.combine(finite_rows[length], vector) for vector in finite_reps]
    assert decode_rows(cohom["native_fortuitous_representatives"]) == [
        native.combine(finite_rows[length], vector) for vector in representatives]
    result = {"passed": True, "rank": rank, "weight": weight, "length": length,
              "all_formal_highest_weight_words_checked": word_checks,
              "independent_literal_Q0_and_nilpotence_inputs": literal_count,
              "complete_native_frame_coordinates": native_coordinates,
              "complete_exact_CRT_zero_coordinates": zero_coordinates,
              "formal_cohomology_dimension": len(formal_reps),
              "finite_cohomology_dimension": len(finite_reps),
              "formal_image_dimension": image_rank,
              "fortuitous_quotient_dimension": len(representatives),
              "full_weight_space": full_weight_space,
              "all_three_finite_relation_spaces_verified": True,
              "all_classical_homogeneous_cycles_verified": True,
              "wall_ns": time.monotonic_ns() - start,
              "shared_dependencies": "Full character arithmetic, formal enumeration, and native trace backend; the literal Taylor differential and rank/kernel/dual acceptance argument are independently checked."}
    native.save_json(workdir / "verification.json", result)
    print(json.dumps(result, sort_keys=True), flush=True)
    return result
