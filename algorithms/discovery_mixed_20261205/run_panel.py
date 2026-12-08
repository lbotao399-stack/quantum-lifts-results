#!/usr/bin/env python3
"""Run registered complete mixed-flavour tasks with bounded, retained attempts.

Only authenticated completed packets can be resumed. A failed or interrupted
attempt remains in place; a fresh workroot is required for another attempt.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import resource
import signal
import subprocess
import sys
import time
import traceback

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump(path, value):
    Path(path).write_text(json.dumps(value, sort_keys=True, indent=2) + "\n")


def source_pins(registration_path=None):
    """Pin the explicit producer closure, not mutable review/doc inventories."""
    sys.path.insert(0, str(HERE))
    spec = importlib.util.spec_from_file_location("mixed_panel_producer", HERE / "solve.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    records = module.source_inputs()
    files = {ROOT / row["path"] for row in records}
    files.update((HERE / "run_panel.py", HERE / "REGISTER.json"))
    if registration_path is not None:
        files.add(Path(registration_path).resolve())
    if (HERE / "REGISTER_ADDENDUM.json").exists():
        files.add(HERE / "REGISTER_ADDENDUM.json")
    pins = {}
    for path in sorted(files):
        if not path.is_relative_to(ROOT):
            raise ValueError("Producer source outside the repository")
        pins[str(path.relative_to(ROOT))] = sha(path)
    return pins


def task_names(registration_path=None):
    path = HERE / "REGISTER.json" if registration_path is None else Path(registration_path).resolve()
    if path.parent != HERE:
        raise ValueError("Select a public registration file in the algorithm package")
    registration = json.loads(path.read_text())
    tasks = registration["prospective_validation_tasks"]
    names = {task["name"]: task for task in tasks}
    if len(names) != len(tasks):
        raise ValueError("Task names must be unique")
    return names


def verify_packet(directory, task, sources):
    """Authenticate the constructor's exact bytes and input contract."""
    certificate = json.loads((directory / "finite_certificate.json").read_text())
    constructor = json.loads((directory / "receipt.json").read_text())
    if not certificate.get("passed") or not constructor.get("passed"):
        raise ValueError("Constructor did not certify a complete result")
    for record in (certificate, constructor):
        if (record["rank"], record["weight"], record["source_length"]) != (
                task["rank"], task["weight"], task["length"]):
            raise ValueError("Constructor output does not match the registered task")
    for filename, digest in constructor["output_sha256"].items():
        if Path(filename).is_absolute() or ".." in Path(filename).parts:
            raise ValueError("Output receipt contains an unsafe path")
        if sha(directory / filename) != digest:
            raise ValueError("Constructor output hash mismatch: " + filename)
    for row in constructor["source_only_inputs"]:
        if sources.get(row["path"]) != row["sha256"]:
            raise ValueError("Unpinned or changed producer source: " + row["path"])
        if sha(ROOT / row["path"]) != row["sha256"]:
            raise ValueError("Producer source changed during execution")
    return certificate, constructor


def authenticate_completed(directory, run_receipt, expected_task, current_sources, execution_variant):
    receipt = json.loads(run_receipt.read_text())
    if receipt.get("exit_code") != 0 or not receipt.get("passed"):
        raise ValueError("Only a completed successful packet may be resumed")
    if (receipt["task"] != expected_task or receipt["source_sha256"] != current_sources
            or receipt.get("execution_variant") != execution_variant):
        raise ValueError("Resume task or producer source pins differ")
    if sha(directory / "receipt.json") != receipt["constructor_receipt_sha256"]:
        raise ValueError("Resume constructor receipt hash mismatch")
    verify_packet(directory, expected_task, current_sources)
    return receipt


def execute_bounded(command, environment, log_path, timeout_seconds):
    """Bound the whole isolated process group, including evaluator children."""
    if timeout_seconds <= 0:
        raise ValueError("A positive process timeout is required")
    timed_out = False
    with log_path.open("x") as log:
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
            # A direct parent can exit while one descendant still runs.
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
    return exit_code, timed_out


def run_one(name, task, workroot, *, resume=False, python=sys.executable,
            timeout_seconds=None, disable_modular_zero=False, registration_path=None):
    sources = source_pins(registration_path)
    disable_modular_zero = bool(disable_modular_zero or task.get("disable_modular_zero", False))
    execution_variant = "full_rational" if disable_modular_zero else "modular_zero_enabled"
    destination = workroot / name
    receipt_path = workroot / (name + "-run.json")
    log_path = workroot / (name + ".log")
    start_path = workroot / (name + "-start.json")
    if destination.exists() and any(destination.iterdir()):
        if resume and receipt_path.exists():
            result = authenticate_completed(destination, receipt_path, task, sources, execution_variant)
            print(json.dumps({"status": "authenticated_resume", "name": name,
                              "quotient": result["fortuitous_quotient_dimension"]}), flush=True)
            return result
        raise ValueError("Retain this partial or completed directory; use a fresh workroot: " + str(destination))
    if any(path.exists() for path in (receipt_path, log_path, start_path)):
        raise ValueError("Existing logs and receipts must be retained: " + name)
    registered_timeout = task["timeout_seconds"]
    actual_timeout = registered_timeout if timeout_seconds is None else timeout_seconds
    if not 0 < actual_timeout <= registered_timeout:
        raise ValueError("Timeout must be positive and no greater than the registered task limit")
    command = [python, "-B", str(HERE / "solve.py"), "--rank", str(task["rank"]),
               "--weight", *map(str, task["weight"]), "--length", str(task["length"]),
               "--workdir", str(destination)]
    if disable_modular_zero:
        command.append("--disable-modular-zero")
    environment = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                       MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    start = {"schema": "complete-mixed-discovery-run-v1", "task": task,
             "command": command, "source_sha256": sources,
             "candidate_or_rank_supplied": False, "execution_variant": execution_variant,
             "timeout_seconds": actual_timeout,
             "environment": {key: environment.get(key) for key in
                             ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")},
             "python_version": sys.version, "platform": platform.platform()}
    dump(start_path, start)
    print(json.dumps({"status": "starting", "name": name,
                      "timeout_seconds": actual_timeout}), flush=True)
    start_wall, start_cpu = time.monotonic_ns(), time.process_time_ns()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    result = dict(start, passed=False, scientific_status="unknown")
    try:
        exit_code, timed_out = execute_bounded(command, environment, log_path, actual_timeout)
        result.update(exit_code=exit_code, timed_out=timed_out)
        # Fixed start inventory: later review files cannot invalidate a producer.
        unchanged = all((ROOT / path).is_file() and sha(ROOT / path) == digest
                        for path, digest in sources.items())
        result["source_files_unchanged"] = unchanged
        if exit_code == 0 and unchanged and not timed_out:
            certificate, _ = verify_packet(destination, task, sources)
            result.update(passed=True, scientific_status="constructor_complete_independent_review_pending",
                          constructor_receipt_sha256=sha(destination / "receipt.json"),
                          fortuitous_quotient_dimension=certificate["fortuitous_quotient_dimension"])
        if timed_out:
            destination.mkdir(exist_ok=True)
            dump(destination / "runner_termination.json", {
                "status": "unknown", "passed": False,
                "reason": "task_process_group_timeout", "timeout_seconds": actual_timeout,
                "exit_code": exit_code, "no_scientific_result_accepted": True})
    except Exception:
        result["runner_error"] = traceback.format_exc()
    finally:
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        result.update(wall_ns=time.monotonic_ns() - start_wall,
                      runner_cpu_ns=time.process_time_ns() - start_cpu,
                      child_cpu_seconds=(after.ru_utime + after.ru_stime) - (before.ru_utime + before.ru_stime),
                      rusage_children_maxrss_kib_since_runner_start=after.ru_maxrss)
        if log_path.exists():
            result["log_sha256"] = sha(log_path)
        dump(receipt_path, result)
    print(json.dumps({"name": name, "passed": result["passed"],
                      "exit_code": result.get("exit_code"),
                      "timed_out": result.get("timed_out"),
                      "quotient": result.get("fortuitous_quotient_dimension")}), flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registration", type=Path, default=HERE / "REGISTER.json",
                        help="Public prospective registration in this package")
    parser.add_argument("--tasks", nargs="+", required=True,
                        help="Exact registered names, or the single word all")
    parser.add_argument("--workroot", type=Path, required=True)
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--disable-modular-zero", action="store_true",
                        help="Force the registered full rational constructor for a comparison")
    parser.add_argument("--keep-going", action="store_true",
                        help="Retain an unknown task and continue other registered tasks")
    parser.add_argument("--timeout-seconds", type=float, default=None,
                        help="Optional lower timeout; cannot exceed the task registration")
    args = parser.parse_args()
    registered = task_names(args.registration)
    selected = list(registered) if args.tasks == ["all"] else args.tasks
    if len(selected) != len(set(selected)) or any(name not in registered for name in selected):
        raise ValueError("Select distinct exact registered task names")
    args.workroot.mkdir(parents=True, exist_ok=True)
    workroot = args.workroot.resolve()
    results = []
    for name in selected:
        result = run_one(name, registered[name], workroot, resume=args.resume,
                         python=args.python, timeout_seconds=args.timeout_seconds,
                         disable_modular_zero=args.disable_modular_zero,
                         registration_path=args.registration)
        results.append(result)
        dump(workroot / "panel-progress.json", {
            "schema": "mixed-discovery-panel-progress-v1", "requested_names": selected,
            "finished_attempts": len(results), "passed_constructors": sum(row["passed"] for row in results),
            "independent_acceptance_claim": False,
            "results": [{"name": row["task"]["name"], "passed": row["passed"],
                         "scientific_status": row["scientific_status"],
                         "run_receipt_sha256": sha(workroot / (row["task"]["name"] + "-run.json"))}
                        for row in results]})
        if not result["passed"] and not args.keep_going:
            raise RuntimeError("Task failed or remained unknown; retained packet: " + name)
    if not all(row["passed"] for row in results):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
