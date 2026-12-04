#!/usr/bin/env python3
"""Bounded complete formal maps at the Sp4 first residual target."""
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
import resource
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native

WEIGHT = (2, 2, 6, 1, 1)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--length", type=int, choices=(10, 11), required=True)
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 601))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    args.work.mkdir(parents=True, exist_ok=True)
    before = time.process_time_ns()
    code = native.sha256(Path(__file__))
    checkpoint = args.work / f"highest-Y{args.length}.pkl.gz"
    if checkpoint.exists():
        packet = pickle.loads(gzip.decompress(checkpoint.read_bytes()))
        assert packet["code"] == code
        rows, totals = packet["rows"], packet["totals"]
    else:
        by_degree, totals = native.highest_weights(WEIGHT, args.length)
        rows = [row for d in sorted(by_degree) for row in by_degree[d]]
        tmp = checkpoint.with_name(checkpoint.name + ".partial")
        tmp.write_bytes(gzip.compress(pickle.dumps({"code": code, "rows": rows, "totals": totals}, protocol=5), mtime=0))
        tmp.replace(checkpoint)
    print(json.dumps({"stage": "highest", "length": args.length, "rows": len(rows),
                      "cpu_seconds": (time.process_time_ns()-before)/1e9}), flush=True)
    images = [native.q(row) for row in rows]
    assert all(not native.q(row) for row in images)
    minor, _, _ = native.formal_rank(images, 1000003)
    receipt = {"schema": "formal-sp4-first-residual-map-v1", "weight": WEIGHT,
               "length": args.length, "formal_rows": len(rows), "source_code_sha256": code,
               "prime": 1000003, "rank_lower_bound": minor["rank"], "minor": minor,
               "native_dimensions": {str(y): native.dimensions(WEIGHT, y, 4) for y in (10, 11, 12)},
               "cpu_seconds": (time.process_time_ns()-before)/1e9,
               "max_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               "finite_rank_claim": False, "Cartan_injectivity_claim": False}
    native.save_json(args.work / f"formal-Y{args.length}.json", receipt)
    print(json.dumps({key: receipt[key] for key in ("length", "formal_rows", "rank_lower_bound", "cpu_seconds", "max_rss_kib")}), flush=True)


if __name__ == "__main__":
    main()
