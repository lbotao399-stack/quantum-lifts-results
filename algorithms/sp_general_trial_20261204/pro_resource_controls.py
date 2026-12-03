#!/usr/bin/env python3
"""Reproduce synthetic launcher controls; never runs a native charge sector."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import sysconfig
import tarfile
import time

HERE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save(path, value):
    Path(path).write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def make_inputs(directory, case, *, forged=False, formal_draft=False):
    import flint
    directory.mkdir()
    folder = directory / "algorithms/sp_general_trial_20261204"
    folder.mkdir(parents=True)
    for name in ("pro_runtime.py", "pro_control_driver.py"):
        shutil.copyfile(HERE / name, folder / name)
    dependency = Path(flint.__file__).resolve().parent.parent
    mounts = [("/usr", "/usr"), ("/lib", "/lib"), ("/lib64", "/lib64"),
              (sys.prefix, sys.prefix), (str(dependency / "flint"), "/deps/flint"),
              (str(dependency / "python_flint.libs"), "/deps/python_flint.libs")]
    (directory / "sandbox-mounts.tsv").write_text("".join(a + "\t" + b + "\n" for a, b in mounts))
    save(directory / "runtime-config.json", {
        "python_source_paths": ["algorithms/sp_general_trial_20261204"],
        "python_dependency_paths": [sysconfig.get_path("purelib"), "/deps"],
        "entrypoint": "pro_control_driver:run", "environment": {},
    })
    save(directory / "task.json", {"input_kind": "synthetic_resource_control_only", "synthetic_case": case})
    if case == "post_auth_failure":
        interpreter = Path(sys.executable).resolve()
        save(directory / "dependency-manifest.json", {
            "schema": "pro-runtime-dependencies-v1",
            "files": [{"path": str(interpreter), "bytes": interpreter.stat().st_size,
                       "sha256": sha(interpreter)}],
        })
    records = []
    for path in sorted(directory.rglob("*")):
        if path.is_file():
            records.append({"path": str(path.relative_to(directory)), "bytes": path.stat().st_size,
                            "sha256": sha(path),
                            "input_kind": "generic_source" if path.suffix == ".py" else "registration_metadata"})
    manifest = {"schema": "source-only-pro-input-v1", "synthetic_control": not formal_draft,
                "contains_target_outputs": False, "status": "draft_not_registered",
                "files": records, "target_calculations": 0}
    save(directory / "input-manifest.json", manifest)
    expected = sha(directory / "input-manifest.json")
    if forged:
        with (directory / "task.json").open("a") as stream:
            stream.write(" ")
    return expected


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", type=Path, required=True)
    args = parser.parse_args()
    directory = args.workdir.resolve()
    directory.mkdir(parents=True, exist_ok=False)
    started = time.monotonic_ns()
    binary = directory / "pro-resource-launcher"
    compile_command = ["cc", "-O2", "-std=c11", "-Wall", "-Wextra", "-Werror",
               str(HERE / "pro_resource_launcher.c"), "-o", str(binary), "-lrt"]
    subprocess.run(compile_command, check=True)
    cases = [
        ("capabilities", 15, 256 << 20, 16 << 20, 10, True, False, False),
        ("memory", 15, 128 << 20, 16 << 20, 10, True, False, False),
        ("disk", 15, 128 << 20, 8 << 20, 10, True, False, False),
        ("dependencies", 30, 1 << 30, 32 << 20, 20, True, False, False),
        ("CPU", 10, 128 << 20, 16 << 20, 2, False, False, False),
        ("wall", 2, 128 << 20, 16 << 20, 10, False, False, False),
        ("unknown", 15, 128 << 20, 16 << 20, 10, False, False, False),
        ("post_auth_failure", 15, 128 << 20, 16 << 20, 10, False, False, False),
        ("capabilities", 15, 128 << 20, 16 << 20, 10, False, True, False),
        ("capabilities", 15, 128 << 20, 16 << 20, 10, False, False, True),
    ]
    results = []
    for index, (case, wall, memory, disk, cpu, expected_pass, forged, formal) in enumerate(cases):
        name = f"control-{index:02d}-{case}"
        inputs = directory / (name + "-input")
        output = directory / (name + "-output")
        expected = make_inputs(inputs, case, forged=forged, formal_draft=formal)
        command = ["taskset", "--cpu-list", ",".join(map(str, sorted(os.sched_getaffinity(0))[:4])),
                   str(binary), str(inputs), str(output), sys.executable, expected,
                   "formal" if formal else "control"]
        if not formal:
            command += list(map(str, (wall, memory, disk, cpu)))
        completed = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                   text=True, timeout=45)
        (directory / (name + ".log")).write_text(completed.stdout)
        receipt_path = output / "RESOURCE_RECEIPT.json"
        assert receipt_path.is_file(), (name, completed.stdout)
        receipt = json.loads(receipt_path.read_text())
        assert (completed.returncode == 0) is expected_pass, (name, completed.stdout)
        runtime = None
        if receipt["archive_bytes"]:
            with tarfile.open(output / "result.tar", "r:") as archive:
                runtime = json.load(archive.extractfile("RUNTIME_RESULT.json"))
            if expected_pass:
                assert runtime["scientific_status"] == "complete" and runtime["decisive_check_passed"] is True
            else:
                assert runtime["scientific_status"] == "unknown" and runtime["decisive_check_passed"] is False
            if case == "post_auth_failure":
                with tarfile.open(output / "result.tar", "r:") as archive:
                    scientific = json.load(archive.extractfile("SCIENTIFIC_RESULT.json"))
                assert scientific["scientific_status"] == "complete" and scientific["decisive_check_passed"] is True
                assert runtime["failure_type"] == "AssertionError"
        if case in ("CPU", "wall"):
            assert receipt["worker_signal"] == 9 and receipt["status"] == "failed_not_accepted"
        assert receipt["exact_process_count"] == 2
        assert receipt["aggregate_RSS_hard_upper_bytes"] == memory + (128 << 20) or formal
        assert receipt["aggregate_RSS_plus_tmpfs_hard_upper_bytes"] < 17179869184
        assert receipt["task_data_hard_upper_bytes"] < 10737418240
        results.append({"id": name, "expected_pass": expected_pass,
                        "forged_input": forged, "formal_draft_rejected": formal,
                        "returncode": completed.returncode, "resource_receipt": receipt,
                        "resource_receipt_sha256": sha(receipt_path),
                        "runtime_result": runtime})
        print(json.dumps({"case": name, "passed": True, "elapsed_ns": receipt["elapsed_ns"]}), flush=True)
    result = {"schema": "pro-resource-controls-v1", "passed": True,
              "target_calculations": 0, "scientific_points_awarded": 0,
              "elapsed_ns": time.monotonic_ns() - started,
              "launcher_binary_sha256": sha(binary), "compiler": compile_command,
              "sources": {name: sha(HERE / name) for name in (
                  "pro_resource_launcher.c", "pro_runtime.py", "pro_control_driver.py", "pro_resource_controls.py")},
              "cases": results,
              "boundary": "These synthetic controls are launched by an external test harness and are not a formal Pro mathematical trial. The formal command must exec the frozen launcher and pause every other agent's task-dependent tools."}
    save(directory / "CONTROLS.json", result)
    print(json.dumps({"passed": True, "cases": len(results), "receipt": str(directory / "CONTROLS.json")}))


if __name__ == "__main__":
    main()
