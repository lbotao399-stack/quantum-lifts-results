#!/usr/bin/env python3
"""Run one independent packet review with an enclosing process-group limit."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import sys
import time

import run_panel

HERE = Path(__file__).resolve().parent


def run(work, timeout):
    work = Path(work).resolve()
    if not 0 < timeout <= 1200:
        raise ValueError("Independent review timeout must be in (0,1200]")
    output = work / "independent_review.json"
    log = work / "independent_review.log"
    receipt = work / "independent_review_execution.json"
    assert not output.exists() and not log.exists() and not receipt.exists()
    sources = (Path(__file__), HERE / "run_panel.py", HERE / "independent_review.py")
    pins = {str(path): hashlib.sha256(path.read_bytes()).hexdigest() for path in sources}
    environment = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    command = [sys.executable, "-B", str(HERE / "independent_review.py"),
               "--workdir", str(work), "--output", str(output)]
    start = time.monotonic_ns()
    exit_code, timed_out = run_panel.execute_bounded(command, environment, log, timeout)
    result = {"schema": "bounded-independent-mixed-review-v1", "command": command,
              "exit_code": exit_code, "timed_out": timed_out,
              "timeout_seconds": timeout, "process_group_termination_grace_seconds": 5,
              "wall_ns": time.monotonic_ns() - start,
              "child_cpu_seconds": resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime
                                   + resource.getrusage(resource.RUSAGE_CHILDREN).ru_stime,
              "child_peak_rss_kib": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
              "source_pins": pins,
              "source_pins_unchanged": all(hashlib.sha256(Path(path).read_bytes()).hexdigest() == value
                                            for path, value in pins.items()),
              "log_sha256": hashlib.sha256(log.read_bytes()).hexdigest()}
    result["passed"] = (not timed_out and exit_code == 0 and result["source_pins_unchanged"]
                        and output.exists() and json.loads(output.read_text())["passed"])
    if output.exists():
        result["review_sha256"] = hashlib.sha256(output.read_bytes()).hexdigest()
    receipt.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, sort_keys=True))
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--timeout-seconds", type=float, default=1200)
    args = parser.parse_args()
    raise SystemExit(run(args.workdir, args.timeout_seconds))
