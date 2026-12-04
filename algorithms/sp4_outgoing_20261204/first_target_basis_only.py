#!/usr/bin/env python3
"""Regenerate the complete Y10 basis without retrying the recorded dense failure.

The original receipt and checkpoint provenance are preserved. A fresh work
directory receives a newly pinned basis with the same native row order and
normalization; the coordinate and independent replay programs then pin that
new file. This utility does not claim a new execution of the original run.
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
import resource
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 601))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    before = time.process_time_ns()
    args.work.mkdir(parents=True, exist_ok=True)
    output = args.work / "highest-Y10.pkl.gz"
    if output.exists():
        raise SystemExit("Refusing to overwrite an existing basis; use a fresh work directory.")
    by_degree, totals = native.highest_weights((2, 2, 6, 1, 1), 10)
    rows = [row for degree in sorted(by_degree) for row in by_degree[degree]]
    assert len(rows) == 25890
    packet = {"code": native.sha256(__file__), "rows": rows, "totals": totals,
              "basis_provenance": "fresh basis-only generation; not the historical failed rank run"}
    temporary = output.with_name(output.name + ".partial")
    temporary.write_bytes(gzip.compress(pickle.dumps(packet, protocol=5), mtime=0))
    temporary.replace(output)
    receipt = {"schema": "sp4-first-target-basis-only-reproduction-v1", "rows": len(rows),
               "basis_sha256": native.sha256(output), "script_sha256": native.sha256(__file__),
               "native_sha256": native.sha256(native.__file__),
               "cpu_seconds": (time.process_time_ns() - before) / 1e9,
               "max_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    native.save_json(args.work / "basis-only-Y10.json", receipt)
    print(json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
