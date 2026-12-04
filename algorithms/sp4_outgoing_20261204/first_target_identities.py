#!/usr/bin/env python3
"""Bounded literal Pfaffian-image saturation of the complete63-dimensional I12.

Every generated row is a genuine finite Sp4 identity. All mixed source fermion
degrees feed one common image space. A rank below63 is only a lower bound.
"""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
if hasattr(os, "sched_getaffinity"):
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
import argparse
from collections import Counter
import gzip
import hashlib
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
from pfaffian import relation
sys.path.insert(0, str(ROOT / "algorithms/sp4_incoming_20261204"))
from integer_projector import highest, flavour_word
from flint import nmod_mat

WEIGHT = (2, 2, 6, 1, 1)
P = 1000003


def save(path, state):
    tmp = path.with_name(path.name + ".partial")
    tmp.write_bytes(gzip.compress(pickle.dumps(state, protocol=5), mtime=0))
    tmp.replace(path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--soft-cpu", type=int, default=540)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 601))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    args.work.mkdir(parents=True, exist_ok=True)
    started = time.process_time_ns()
    pins = {str(Path(path).relative_to(ROOT)): native.sha256(path) for path in
            [__file__, native.__file__, ROOT / "algorithms/native_solver_20261204/sp3_verify.py",
             ROOT / "algorithms/symplectic_relations_20261204/pfaffian.py",
             ROOT / "algorithms/sp4_incoming_20261204/integer_projector.py",
             ROOT / "algorithms/primitive_search_continuation_20261204/project_parent_highest_weight.py"]}
    target_stable = sum(native.dimensions(WEIGHT, 12, 6).values())
    target_finite = sum(native.dimensions(WEIGHT, 12, 4).values())
    assert (target_stable, target_finite) == (2620, 2557)
    assert all(all(a+b+len(theta) == 1 for a,b,theta in letters)
               for letters in native.contents(WEIGHT, 12))
    goal = target_stable - target_finite
    contents = list(native.contents(WEIGHT, 11))
    checkpoint = args.work / "first-target-identity-images.pkl.gz"
    if checkpoint.exists():
        state = pickle.loads(gzip.decompress(checkpoint.read_bytes()))
        assert state["pins"] == pins
    else:
        state = {"schema": "sp4-first-target-literal-identity-image-v1", "pins": pins,
                 "weight": WEIGHT, "rank": 4, "source_length": 11, "target_length": 12,
                 "terminal_identity_dimension": goal, "attempts": 0, "sources": [], "images": [],
                 "recipes": [], "zero_source": 0, "zero_image": 0, "dependent": 0,
                 "rng_state": None, "cpu_ns_by_attempt": []}
    rng = random.Random(202612042651)
    if state["rng_state"] is not None:
        rng.setstate(state["rng_state"])
    space = RowSpace(P)
    for row in state["images"]:
        assert space.add(row)
    print(json.dumps({"stage": "registered_complete_terminal_inventory", "dimension": goal,
                      "source_contents": len(contents), "retained_image_rank": len(state["images"])}), flush=True)
    while len(state["images"]) < goal:
        if (time.process_time_ns()-started)/1e9 >= args.soft_cpu:
            break
        letters = list(contents[state["attempts"] % len(contents)])
        rng.shuffle(letters)
        attempt = state["attempts"]
        state["attempts"] += 1
        raw = relation(tuple(letters), 4, 0, canonical_literal)
        source = highest(raw, WEIGHT)
        if not source:
            state["zero_source"] += 1
        else:
            image = q_literal(source)
            if not image:
                state["zero_image"] += 1
            elif space.add(image):
                assert all(not raising_literal(source, i) for i in (1, 2, 3))
                assert not q_literal(image)
                state["sources"].append(source)
                state["images"].append(image)
                state["recipes"].append({"attempt": attempt, "pattern": 0,
                                         "letters": [[a,b,list(t)] for a,b,t in letters]})
                print(json.dumps({"stage": "new_complete_image_direction", "rank": len(state["images"]),
                                  "attempt": attempt, "source_terms": len(source), "image_terms": len(image),
                                  "cpu_seconds": (time.process_time_ns()-started)/1e9}), flush=True)
            else:
                state["dependent"] += 1
        if state["attempts"] % 10 == 0 or len(state["images"]) == goal:
            state["rng_state"] = rng.getstate()
            save(checkpoint, state)
            flavour_word.cache_clear()
    state["rng_state"] = rng.getstate()
    state["cpu_ns_by_attempt"].append(time.process_time_ns()-started)
    save(checkpoint, state)
    selected = space.pivots
    minor = nmod_mat([[row.get(w, 0) for w in selected] for row in state["images"]], P)
    determinant = int(minor.det())
    assert determinant
    certificate = {key: value for key,value in state.items() if key not in ("sources", "images", "rng_state")}
    certificate.update({"sources": native.export_rows(state["sources"]), "images": native.export_rows(state["images"]),
                        "native_coordinate_words": [native.encoded(w) for w in selected],
                        "prime": P, "image_rank_lower_bound": len(state["images"]), "determinant": determinant,
                        "terminal_identity_saturated": len(state["images"]) == goal,
                        "max_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                        "proof": "Each source is the full projected literal polarized rank8 symplectic Pfaffian identity. Its complete Q0 image is ranked jointly. Rank63 saturates the independently reconstructed complete terminal identity dimension. Lower rank remains partial."})
    native.save_json(args.work / "first-target-identity-images.json.gz", certificate)
    print(json.dumps({key: certificate[key] for key in ("attempts", "image_rank_lower_bound", "determinant", "terminal_identity_saturated", "max_rss_kib")}), flush=True)


if __name__ == "__main__":
    main()
