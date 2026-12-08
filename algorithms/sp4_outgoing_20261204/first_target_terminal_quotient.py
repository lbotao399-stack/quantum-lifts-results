#!/usr/bin/env python3
"""Exact terminal identity directions modulo the complete formal boundary space.

Five such directions, together with 58 actual identity images and the complete
terminal identity dimension 63, close the finite first-target rank argument.
This is a bounded continuation calculation, not a public preregistration or a
new discovery/performance claim. All projected polynomials remain complete.
"""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
if hasattr(os, "sched_getaffinity"):
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
import argparse
import gzip
import json
from pathlib import Path
import pickle
import random
import resource
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native
from sp3_verify import canonical_literal, q_literal, raising_literal
sys.path.insert(0, str(ROOT / "algorithms/symplectic_relations_20261204"))
from generate import RowSpace
from pfaffian import patterns, relation
sys.path.insert(0, str(ROOT / "algorithms/sp4_incoming_20261204"))
from integer_projector import highest, flavour_word
from flint import nmod_mat
import numpy as np

WEIGHT = (2, 2, 6, 1, 1)
P = 1000003


def save_pickle(path, value):
    temporary = path.with_name(path.name + ".partial")
    temporary.write_bytes(gzip.compress(pickle.dumps(value, protocol=5), mtime=0))
    temporary.replace(path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--soft-cpu", type=int, default=540)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 601))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    started = time.process_time_ns()
    args.work.mkdir(parents=True, exist_ok=True)
    source_path = args.work / "highest-Y11.pkl.gz"
    formal_path = args.work / "formal-Y11.json"
    identity_path = args.work / "first-target-identity-images.json.gz"
    identity = json.loads(gzip.decompress(identity_path.read_bytes()))
    achieved = identity["image_rank_lower_bound"]
    terminal_stable = sum(native.dimensions(WEIGHT, 12, 6).values())
    terminal_finite = sum(native.dimensions(WEIGHT, 12, 4).values())
    terminal_identities = terminal_stable - terminal_finite
    assert (terminal_stable, terminal_finite, terminal_identities) == (2620, 2557, 63)
    goal = terminal_identities - achieved
    assert goal > 0
    input_paths = [Path(__file__), Path(native.__file__),
                   ROOT / "algorithms/native_solver_20261204/sp3_verify.py",
                   ROOT / "algorithms/symplectic_relations_20261204/pfaffian.py",
                   ROOT / "algorithms/symplectic_relations_20261204/generate.py",
                   ROOT / "algorithms/sp4_incoming_20261204/integer_projector.py",
                   ROOT / "algorithms/primitive_search_continuation_20261204/project_parent_highest_weight.py",
                   source_path, formal_path, identity_path]
    pins = {str(path.resolve().relative_to(ROOT)): native.sha256(path) for path in input_paths}
    formal = json.loads(formal_path.read_text())
    source_ids = formal["minor"]["rows"]
    assert len(source_ids) == formal["rank_lower_bound"] == 2602
    sources = pickle.loads(gzip.decompress(source_path.read_bytes()))["rows"]
    boundary_rows = [q_literal(sources[index]) for index in source_ids]
    del sources
    sparse, boundary_words = native.sparse_matrix(boundary_rows)
    assert len(boundary_words) == 21216
    boundary_set = set(boundary_words)
    columns = [boundary_words[index] for index in formal["minor"]["columns"]]
    positions = {word: i for i, word in enumerate(columns)}
    matrix = nmod_mat(2602, 2602, P)
    for i, row in enumerate(boundary_rows):
        for word, value in row.items():
            j = positions.get(word)
            if j is not None:
                matrix[i, j] = value
    boundary_determinant = int(matrix.det())
    assert boundary_determinant == formal["minor"]["determinant"] == 522490
    assert 2602 * int(max(abs(sparse.data))) * (P - 1) < 2**63
    print(json.dumps({"stage": "complete_formal_boundary_basis", "rank": 2602,
                      "native_words": len(boundary_words), "identity_image_lower_bound": achieved,
                      "required_quotient_directions": goal,
                      "cpu_seconds": (time.process_time_ns() - started) / 1e9}), flush=True)
    checkpoint = args.work / "first-target-terminal-quotient.pkl.gz"
    if checkpoint.exists():
        state = pickle.loads(gzip.decompress(checkpoint.read_bytes()))
        assert state["pins"] == pins
    else:
        state = {"schema": "sp4-first-terminal-identity-quotient-v1", "pins": pins,
                 "weight": WEIGHT, "rank": 4, "length": 12, "prime": P,
                 "terminal_identity_dimension": terminal_identities,
                 "identity_image_rank_lower_bound": achieved,
                 "required_quotient_directions": goal, "attempts": 0,
                 "identities": [], "residuals": [], "boundary_coefficients": [],
                 "recipes": [], "zero": 0, "dependent": 0, "rng_state": None,
                 "cpu_ns_by_process": []}
    rng = random.Random(202612046312)
    if state["rng_state"] is not None:
        rng.setstate(state["rng_state"])
    space = RowSpace(P)
    for row in state["residuals"]:
        assert space.add(row)
    contents = list(native.contents(WEIGHT, 12))
    allowed = patterns(4, 12)
    assert len(allowed) == 3
    inverse = None
    while len(state["identities"]) < goal:
        if (time.process_time_ns() - started) / 1e9 >= args.soft_cpu:
            break
        attempt = state["attempts"]
        letters = list(contents[attempt % len(contents)])
        rng.shuffle(letters)
        pattern = (attempt // len(contents)) % len(allowed)
        state["attempts"] += 1
        row = highest(relation(tuple(letters), 4, pattern, canonical_literal), WEIGHT)
        if not row:
            state["zero"] += 1
            continue
        assert not q_literal(row)
        assert all(not raising_literal(row, i) for i in (1, 2, 3))
        # The inverse is used solely to choose a small exact minor. The public
        # certificate is an ordinary raw-word 2602+goal square determinant.
        if inverse is None:
            inverse = matrix.inv()
        restricted = nmod_mat([[row.get(word, 0) for word in columns]], P)
        coefficients = [int(value) for value in (restricted * inverse).tolist()[0]]
        reconstructed = np.asarray(coefficients, dtype=np.int64) @ sparse
        residual = {word: (int(row.get(word, 0)) - int(value)) % P
                    for word, value in zip(boundary_words, reconstructed)
                    if (int(row.get(word, 0)) - int(value)) % P}
        residual.update({word: value % P for word, value in row.items()
                         if word not in boundary_set and value % P})
        assert not any(residual.get(word, 0) for word in columns)
        if space.add(residual):
            state["identities"].append(row)
            state["residuals"].append(residual)
            state["boundary_coefficients"].append(coefficients)
            state["recipes"].append({"attempt": attempt, "pattern": pattern,
                                     "letters": [[a,b,list(theta)] for a,b,theta in letters]})
            state["rng_state"] = rng.getstate()
            save_pickle(checkpoint, state)
            print(json.dumps({"stage": "new_terminal_identity_quotient_direction",
                              "rank": len(state["identities"]), "attempt": attempt,
                              "identity_terms": len(row), "residual_terms": len(residual),
                              "cpu_seconds": (time.process_time_ns() - started) / 1e9}), flush=True)
        else:
            state["dependent"] += 1
        flavour_word.cache_clear()
    state["rng_state"] = rng.getstate()
    state["cpu_ns_by_process"].append(time.process_time_ns() - started)
    save_pickle(checkpoint, state)
    selected = space.pivots
    schur = nmod_mat([[row.get(word, 0) for word in selected] for row in state["residuals"]], P)
    schur_determinant = int(schur.det()) if selected else 1
    assert schur_determinant
    all_columns = columns + selected
    size = 2602 + len(selected)
    combined = nmod_mat(size, size, P)
    lookup = {word: j for j, word in enumerate(all_columns)}
    for i, row in enumerate(boundary_rows + state["identities"]):
        for word, value in row.items():
            j = lookup.get(word)
            if j is not None:
                combined[i, j] = value
    joint_determinant = int(combined.det())
    assert joint_determinant == boundary_determinant * schur_determinant % P
    certificate = {key: value for key, value in state.items()
                   if key not in ("identities", "residuals", "rng_state")}
    complete = len(selected) == goal
    certificate.update({"identities": native.export_rows(state["identities"]),
                        "formal_boundary_source_ids": source_ids,
                        "native_coordinate_words": [native.encoded(word) for word in all_columns],
                        "formal_boundary_rank": 2602,
                        "formal_boundary_determinant": boundary_determinant,
                        "terminal_identity_quotient_rank_lower_bound": len(selected),
                        "joint_rank_lower_bound": size,
                        "schur_minor": [[int(value) for value in row] for row in schur.tolist()],
                        "schur_determinant": schur_determinant,
                        "joint_determinant": joint_determinant,
                        "complete": complete,
                        "finite_first_target_cohomology_dimension": 0 if complete else None,
                        "max_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                        "proof": "The full terminal identity space has dimension63. Actual identity images give the stated intersection lower bound; the joint nonzero raw-word minor gives the complementary quotient lower bound. When both add to63, the intersection equals the actual identity image space. Combined with formal H11=0 this proves finite H11=0."})
    native.save_json(args.work / "first-target-terminal-quotient.json.gz", certificate)
    print(json.dumps({key: certificate[key] for key in
                      ("attempts", "terminal_identity_quotient_rank_lower_bound", "joint_rank_lower_bound",
                       "joint_determinant", "complete", "max_rss_kib")}), flush=True)


if __name__ == "__main__":
    main()
