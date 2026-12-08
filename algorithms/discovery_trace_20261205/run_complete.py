#!/usr/bin/env python3
"""Fresh full Sp3 discovery and decisive verification with either backend."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))

import sp3
import sp3_native as native
import sp3_verify
from exact_trace import install


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("reference", "integer"), required=True)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--cache-mib", type=int, default=128)
    args = parser.parse_args()
    wall, cpu = time.monotonic_ns(), time.process_time_ns()
    child0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    evaluator = None
    generation_statistics = None
    if args.mode == "integer":
        evaluator = install(native, args.workdir.with_name(args.workdir.name + "-build"),
                            args.cache_mib * 1024**2)
        original_verify = sp3_verify.verify

        def independent_phase(workdir):
            nonlocal generation_statistics
            generation_statistics = dict(evaluator.statistics)
            evaluator.clear()
            # Decisive verification independently regenerates every native
            # coordinate. No constructor cache is available to this phase.
            return original_verify(workdir)

        sp3_verify.verify = independent_phase
    try:
        result = sp3.run_complete("Sp", {"rank": 3, "weight": [3, 3, 5, 0, 0], "length": 9},
                                  "complete-fortuity-quotient", args.workdir, "optimized")
        child = resource.getrusage(resource.RUSAGE_CHILDREN)
        source = json.loads((args.workdir / "receipt.json").read_text())
        record = {
            "passed": True, "backend": args.mode,
            "wall_ns": time.monotonic_ns() - wall,
            "parent_cpu_ns": time.process_time_ns() - cpu,
            "child_cpu_ns": round(1e9 * (child.ru_utime + child.ru_stime - child0.ru_utime - child0.ru_stime)),
            "parent_peak_rss_kib_not_simultaneous_process_tree": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "children_peak_rss_kib_not_simultaneous_process_tree": child.ru_maxrss,
            "complete_generation_and_decisive_verification": True,
            "construction_cache_cleared_before_verification": args.mode == "integer",
            "mathematical_output_sha256": source["output_sha256"],
            "generation_statistics": generation_statistics,
            "whole_run_statistics": dict(evaluator.statistics) if evaluator else None,
            "driver_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "complete_run": result,
            "score_gate_claim": None,
            "measurement_scope": "One cold end-to-end known-sector replay; not a registered multi-task performance campaign."
        }
        native.save_json(args.workdir / "algorithm_receipt.json", record)
        print(json.dumps(record), flush=True)
    except BaseException:
        if evaluator:
            args.workdir.mkdir(parents=True, exist_ok=True)
            native.save_json(args.workdir / "algorithm_failure_stats.json", dict(evaluator.statistics))
        raise


if __name__ == "__main__":
    main()
