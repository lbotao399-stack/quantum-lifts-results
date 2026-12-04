#!/usr/bin/env python3
"""Reconstruct the registered Sp4 full-jet complex from definitions only.

Checkpoints contain complete cochains and full literal derivatives. No target
representative, finite relation, historical rank, or selected pivot is input.
This stage alone makes no finite-rank or primitive-cohomology claim.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import pickle
import resource
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native
from sp3_blocks import skeleton


def run(output, lengths, weight=(3,3,7,0,0), rank=4):
    output.mkdir(parents=True, exist_ok=True)
    for length in lengths:
        checkpoint = output / f"formal-Y{length}.pkl.gz"
        if checkpoint.exists():
            print(json.dumps({"event": "retained_checkpoint", "length": length,
                              "sha256": native.sha256(checkpoint)}), flush=True)
            continue
        started = time.monotonic_ns()
        cpu = time.process_time_ns()
        by_degree, totals = native.highest_weights(tuple(weight), length)
        assert len(by_degree) == 1
        degree, rows = next(iter(by_degree.items()))
        print(json.dumps({"event": "complete_formal_basis", "length": length,
                          "fermion_degree": degree, "dimension": len(rows),
                          "construction_totals": totals,
                          "elapsed_ns": time.monotonic_ns() - started}), flush=True)
        images = []
        for i, row in enumerate(rows):
            image = native.q(row)
            assert not native.q(image)
            images.append(image)
            if (i + 1) % 1000 == 0:
                print(json.dumps({"event": "literal_Q0_and_nilpotence",
                                  "length": length, "done": i + 1,
                                  "total": len(rows)}), flush=True)
        groups = {}
        for i, row in enumerate(rows):
            keys = {skeleton(word) for word in row}
            assert len(keys) == 1
            groups.setdefault(next(iter(keys)), []).append(i)
        data = dict(weight=tuple(weight), length=length, degree=degree,
                    rows=rows, images=images, groups=groups, totals=totals)
        checkpoint.write_bytes(gzip.compress(pickle.dumps(data, protocol=5), mtime=0))
        record = dict(status="complete_formal_checkpoint_only", length=length,
                      weight=list(weight), rank=rank, fermion_degree=degree,
                      formal_dimension=len(rows), source_terms=sum(map(len, rows)),
                      image_terms=sum(map(len, images)), nilpotence_columns=len(rows),
                      skeleton_blocks=[dict(skeleton=key, dimension=len(ids))
                                       for key, ids in sorted(groups.items())],
                      elapsed_ns=time.monotonic_ns() - started,
                      cpu_ns=time.process_time_ns() - cpu,
                      max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      checkpoint_sha256=native.sha256(checkpoint),
                      code_sha256=native.sha256(__file__),
                      native_source_sha256=native.sha256(native.__file__),
                      finite_relation_or_cohomology_claim=False,
                      primitive_or_score_claim=False)
        native.save_json(output / f"formal-Y{length}.json", record)
        print(json.dumps(record), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--lengths", type=int, nargs="+", default=[11, 12, 10, 13])
    parser.add_argument("--weight", type=int, nargs=5, default=[3,3,7,0,0])
    parser.add_argument("--rank", type=int, default=4)
    args = parser.parse_args()
    assert args.rank >= 2 and all(length >= 2 for length in args.lengths)
    run(args.output, args.lengths, tuple(args.weight), args.rank)
