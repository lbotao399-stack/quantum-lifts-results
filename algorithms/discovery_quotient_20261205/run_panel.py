#!/usr/bin/env python3
"""Serial registered quotient runs with immutable-input and resume checks.

Completed target packets are accepted only as authenticated resume outputs;
they are never supplied to a fresh constructor as inputs. Failed or partial
directories are retained and are not silently overwritten.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import signal
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump(path, value):
    Path(path).write_text(json.dumps(value, sort_keys=True, indent=2)+"\n")


def source_pins():
    files = {HERE/"run_panel.py", HERE/"solve.py", HERE/"REGISTER.json"}
    for directory in (ROOT/"algorithms/discovery_core_20261205",
                      ROOT/"algorithms/native_solver_20261204",
                      ROOT/"algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync"):
        files.update(directory.glob("*.py"))
        files.update(directory.glob("*.cpp"))
    base = ROOT/"algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn"
    files.add(base/"src/exact_dims.py")
    files.update((base/"vendor/fortuity").rglob("*.py"))
    return {str(path.relative_to(ROOT)): sha(path) for path in sorted(files)}


def task_names():
    registration = json.loads((HERE/"REGISTER.json").read_text())
    tasks = registration["prospective_validation_tasks"]
    names = {f"sp{task['rank']}-y{task['length']}": task for task in tasks}
    if len(names) != len(tasks):
        raise ValueError("Registration has ambiguous rank/length task names")
    return names


def authenticate_completed(directory, run_receipt, expected_task, current_sources):
    receipt = json.loads(run_receipt.read_text())
    assert receipt["exit_code"] == 0 and receipt["passed"]
    assert receipt["task"] == expected_task
    assert receipt["source_sha256"] == current_sources
    assert sha(directory/"receipt.json") == receipt["constructor_receipt_sha256"]
    certificate = json.loads((directory/"finite_certificate.json").read_text())
    assert certificate["rank"] == expected_task["rank"]
    assert certificate["weight"] == expected_task["weight"]
    assert certificate["source_length"] == expected_task["length"]
    constructor = json.loads((directory/"receipt.json").read_text())
    for filename, digest in constructor["output_sha256"].items():
        assert sha(directory/filename) == digest
    for row in constructor["source_only_inputs"]:
        assert sha(ROOT/row["path"]) == row["sha256"]
    return receipt


def execute_bounded(command, environment, log_path, timeout_seconds):
    """Bound the whole child process group, including compilers and evaluators."""
    if timeout_seconds <= 0:
        raise ValueError("A positive process timeout is required")
    timed_out = False
    with log_path.open("w") as log:
        process = subprocess.Popen(command, env=environment, stdout=log,
                                   stderr=subprocess.STDOUT, start_new_session=True)
        try:
            exit_code = process.wait(timeout=timeout_seconds)
        except subprocess.TimeoutExpired:
            timed_out = True
            try:
                os.killpg(process.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            try:
                exit_code = process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                exit_code = process.wait()
            # A descendant may outlive its direct parent after SIGTERM.
            # The isolated process group belongs exclusively to this task.
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
    return exit_code, timed_out


def run_one(name, task, workroot, *, resume=False, python=sys.executable, timeout_seconds=1200):
    sources = source_pins()
    destination = workroot/name
    receipt_path = workroot/(name+"-run.json")
    log_path = workroot/(name+".log")
    if destination.exists() and any(destination.iterdir()):
        if resume and receipt_path.exists():
            return authenticate_completed(destination, receipt_path, task, sources)
        raise ValueError(f"Retain existing partial output and choose a fresh workroot: {destination}")
    if receipt_path.exists() or log_path.exists():
        raise ValueError(f"Existing log/receipt must be retained: {name}")
    command = [python, "-B", str(HERE/"solve.py"), "--rank", str(task["rank"]),
               "--weight", *map(str, task["weight"]), "--length", str(task["length"]),
               "--workdir", str(destination)]
    environment = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                       MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    start_wall, start_cpu = time.monotonic_ns(), time.process_time_ns()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = dict(schema="generic-quotient-panel-run-v1", task=task, command=command,
                 source_sha256=sources, candidate_or_rank_supplied=False,
                 timeout_seconds=timeout_seconds,
                 environment={key: environment.get(key) for key in
                              ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")},
                 python_version=sys.version, platform=platform.platform())
    dump(workroot/(name+"-start.json"), start)
    print(json.dumps(dict(status="starting", name=name, command=command)), flush=True)
    exit_code, timed_out = execute_bounded(command, environment, log_path, timeout_seconds)
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    sources_unchanged = source_pins() == sources
    result = dict(start, exit_code=exit_code, timed_out=timed_out,
                  source_files_unchanged=sources_unchanged,
                  wall_ns=time.monotonic_ns()-start_wall,
                  runner_cpu_ns=time.process_time_ns()-start_cpu,
                  child_cpu_seconds=(after.ru_utime+after.ru_stime)-(before.ru_utime+before.ru_stime),
                  log_sha256=sha(log_path), passed=False)
    if exit_code == 0 and sources_unchanged and not timed_out:
        constructor = json.loads((destination/"receipt.json").read_text())
        for filename, digest in constructor["output_sha256"].items():
            assert sha(destination/filename) == digest
        for row in constructor["source_only_inputs"]:
            assert sha(ROOT/row["path"]) == row["sha256"]
        certificate = json.loads((destination/"finite_certificate.json").read_text())
        assert certificate["rank"] == task["rank"] and certificate["weight"] == task["weight"]
        assert certificate["source_length"] == task["length"]
        result.update(passed=True, constructor_receipt_sha256=sha(destination/"receipt.json"),
                      fortuitous_quotient_dimension=certificate["fortuitous_quotient_dimension"],
                      scientific_verification="Constructor checks passed; independent decisive replay is separate.")
    dump(receipt_path, result)
    if timed_out:
        destination.mkdir(exist_ok=True)
        dump(destination/"runner_termination.json", dict(status="unknown", passed=False,
             reason="task_process_group_timeout", timeout_seconds=timeout_seconds,
             exit_code=exit_code, no_scientific_result_accepted=True))
    print(json.dumps(dict(name=name, passed=result["passed"], exit_code=exit_code,
                          sources_unchanged=sources_unchanged,
                          timed_out=timed_out,
                          quotient=result.get("fortuitous_quotient_dimension"))), flush=True)
    if not result["passed"]:
        raise RuntimeError(f"Task {name} failed or sources changed; inspect retained log and receipt")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tasks", nargs="+", required=True)
    parser.add_argument("--workroot", type=Path, required=True)
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--timeout-seconds", type=float, default=1200,
                        help="Per-task process-group limit; timeout remains an unknown result.")
    args = parser.parse_args()
    registered = task_names()
    if len(args.tasks) != len(set(args.tasks)) or any(name not in registered for name in args.tasks):
        raise ValueError("Select distinct names from the exact prospective registration")
    args.workroot.mkdir(parents=True, exist_ok=True)
    for name in args.tasks:
        run_one(name, registered[name], args.workroot.resolve(), resume=args.resume,
                python=args.python, timeout_seconds=args.timeout_seconds)


if __name__ == "__main__":
    main()
