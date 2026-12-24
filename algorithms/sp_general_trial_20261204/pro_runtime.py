#!/usr/bin/env python3
"""In-process authenticated trial entry; called only by pro_resource_launcher.

The frozen input tree contains source definitions and generic dependencies,
never a target certificate.  Reading task.json, every mathematical operation,
every decisive checker and the final archive occur after the launch clock.
This module does not decide any scientific gate or award a score.
"""
from __future__ import annotations

import hashlib
import importlib
import json
import os
from pathlib import Path
import stat
import sys
import tarfile
import time
import traceback

ENGINE = Path("/engine")
WORK = Path("/work")


def digest(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as stream:
        while block := stream.read(1024 * 1024):
            value.update(block)
    return value.hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def regular_files(root):
    result = {}
    for path in root.rglob("*"):
        mode = path.lstat().st_mode
        if stat.S_ISDIR(mode):
            continue
        assert stat.S_ISREG(mode), ("Non-regular input/output", str(path))
        result[str(path.relative_to(root))] = path
    return result


def authenticate():
    manifest_path = ENGINE / "input-manifest.json"
    expected = os.environ["PRO_MANIFEST_SHA256"]
    assert len(expected) == 64 and digest(manifest_path) == expected
    manifest = json.loads(manifest_path.read_text())
    assert manifest["schema"] == "source-only-pro-input-v1"
    control = os.environ["PRO_CONTROL_MODE"] == "1"
    assert manifest["synthetic_control"] is control
    assert manifest["contains_target_outputs"] is False
    if not control:
        assert manifest["status"] == "frozen_for_registered_fresh_attempt"
        assert len(manifest["prospective_registration_commit"]) == 40
        assert all(c in "0123456789abcdef" for c in manifest["prospective_registration_commit"])
        assert manifest["all_other_agents_tool_work_paused"] is True
        assert manifest["prior_attempt_history_retained"] is True
    files = regular_files(ENGINE)
    assert set(files) == {"input-manifest.json", *(row["path"] for row in manifest["files"])}
    for row in manifest["files"]:
        path = files[row["path"]]
        assert path.stat().st_size == row["bytes"]
        assert digest(path) == row["sha256"], row["path"]
        assert row["input_kind"] in {
            "generic_source", "generic_dependency", "generic_convention",
            "registration_metadata", "task_charges_only", "reviewed_family_coverage",
        }
    dependency_path = ENGINE / "dependency-manifest.json"
    assert dependency_path.is_file() or control, "Formal trial requires frozen dependency file hashes"
    if dependency_path.is_file():
        dependencies = json.loads(dependency_path.read_text())
        assert dependencies["schema"] == "pro-runtime-dependencies-v1"
        assert dependencies["files"]
        for row in dependencies["files"]:
            path = Path(row["path"])
            assert path.is_absolute() and not path.is_relative_to(WORK)
            assert path.stat().st_size == row["bytes"] and digest(path) == row["sha256"], row["path"]
        manifest["authenticated_dependency_paths"] = {str(Path(row["path"]).resolve())
                                                     for row in dependencies["files"]}
    task = json.loads((ENGINE / "task.json").read_text())
    assert task["input_kind"] == "group_and_complete_charges_only" or control
    assert not any(key in task for key in (
        "candidate", "known_rank", "known_answer", "relation_matrix", "dual",
        "correction_chain", "archive", "prior_output", "cached_frame",
    ))
    return manifest, task


def authenticate_loaded_modules(manifest):
    if "authenticated_dependency_paths" not in manifest:
        assert manifest["synthetic_control"] is True
        return {"checked": False, "reason": "resource-only synthetic controls"}
    dependencies = manifest["authenticated_dependency_paths"]
    records = []
    unfrozen_modules = []
    for name, module in sorted(sys.modules.items()):
        filename = getattr(module, "__file__", None)
        if filename is None:
            continue
        path = Path(filename).resolve()
        if not path.is_relative_to(ENGINE) and str(path) not in dependencies:
            unfrozen_modules.append({"module": name, "path": str(path)})
        records.append({"module": name, "path": str(path), "sha256": digest(path)})
    assert str(Path(sys.executable).resolve()) in dependencies
    mapped = []
    unfrozen_mapped = []
    for line in Path("/proc/self/maps").read_text().splitlines():
        fields = line.split(maxsplit=5)
        if len(fields) == 6 and fields[5].startswith("/"):
            path = Path(fields[5]).resolve()
            # Read-only mapped engine data and mapped generated certificate
            # files are already covered by their respective input/output
            # manifests; every external mapped dependency must be frozen.
            if not (path.is_relative_to(ENGINE) or path.is_relative_to(WORK) or str(path) in dependencies):
                unfrozen_mapped.append(str(path))
            mapped.append(str(path))
    report = {"checked": True, "modules": records, "mapped_files": sorted(set(mapped)),
              "unfrozen_modules": unfrozen_modules, "unfrozen_mapped_files": sorted(set(unfrozen_mapped))}
    write_json(WORK / "LOADED_DEPENDENCY_AUDIT.json", report)
    assert not unfrozen_modules and not unfrozen_mapped, {
        "unfrozen_modules": unfrozen_modules, "unfrozen_mapped_files": sorted(set(unfrozen_mapped))}
    return report


def archive():
    # Output metadata and hard bounds are preserved even when a scientific
    # calculation fails normally.  Fatal resource exhaustion may prevent this;
    # the external supervisor retains STARTED/RESOURCE_RECEIPT and a log tail.
    files = regular_files(WORK)
    records = [{"path": name, "bytes": path.stat().st_size, "sha256": digest(path)}
               for name, path in sorted(files.items()) if name != "trial.log"]
    write_json(WORK / "OUTPUT_MANIFEST.json", {
        "schema": "bounded-runtime-output-v1", "files": records,
        "log_note": "trial.log may receive the final export diagnostics; it is included in the tar but excluded from this self-contained hash table",
    })
    sys.stdout.flush()
    sys.stderr.flush()
    with os.fdopen(3, "wb", closefd=True) as destination:
        with tarfile.open(fileobj=destination, mode="w|", format=tarfile.PAX_FORMAT) as output:
            for path in sorted(WORK.iterdir()):
                output.add(path, arcname=path.name, recursive=True)


def main():
    start = time.clock_gettime_ns(time.CLOCK_BOOTTIME)
    status = {
        "scientific_status": "unknown", "decisive_check_passed": False,
        "scientific_points_awarded": 0,
        "launcher_disclosure_boottime_ns": int(os.environ["PRO_DISCLOSURE_BOOTTIME_NS"]),
        "launcher_disclosure_realtime_ns": int(os.environ["PRO_DISCLOSURE_REALTIME_NS"]),
        "bootstrap_started_boottime_ns": start,
        "pid": os.getpid(), "available_affinity": sorted(os.sched_getaffinity(0)),
        "process_limits": Path("/proc/self/limits").read_text(),
        "process_security": "\n".join(line for line in Path("/proc/self/status").read_text().splitlines()
                                      if line.startswith(("Cap", "NoNewPrivs", "Seccomp", "Threads"))),
        "network_policy": "private network namespace plus socket/socketpair syscalls denied",
    }
    success = False
    try:
        manifest, task = authenticate()
        assert os.getpid() == 1, "Worker must be PID1 in its private namespace"
        assert len(status["available_affinity"]) <= 4
        status["input_manifest_sha256"] = os.environ["PRO_MANIFEST_SHA256"]
        status["synthetic_control"] = manifest["synthetic_control"]
        write_json(WORK / "INPUT_AUTHENTICATION.json", {
            "passed": True, "manifest_sha256": status["input_manifest_sha256"],
            "files": manifest["files"], "task": task,
            "authenticated_boottime_ns": time.clock_gettime_ns(time.CLOCK_BOOTTIME),
        })
        runtime = json.loads((ENGINE / "runtime-config.json").read_text())
        for path in reversed(runtime.get("python_dependency_paths", [])):
            resolved = Path(path).resolve()
            assert resolved.is_absolute() and not resolved.is_relative_to(WORK)
            assert resolved.is_dir()
            sys.path.insert(0, str(resolved))
        for path in reversed(runtime["python_source_paths"]):
            resolved = (ENGINE / path).resolve()
            assert resolved.is_relative_to(ENGINE) and resolved.is_dir()
            sys.path.insert(0, str(resolved))
        for name, value in runtime.get("environment", {}).items():
            assert name.startswith(("SP_", "QUANTUM_")), ("Unexpected runtime environment", name)
            assert isinstance(value, str)
            os.environ[name] = value
        assert runtime["entrypoint"].count(":") == 1
        module_name, function_name = runtime["entrypoint"].split(":")
        module = importlib.import_module(module_name)
        assert Path(module.__file__).resolve().is_relative_to(ENGINE)
        result = getattr(module, function_name)(task=task, workdir=WORK / "calculation")
        assert isinstance(result, dict)
        write_json(WORK / "SCIENTIFIC_RESULT.json", result)
        status["scientific_status"] = result.get("scientific_status", "unknown")
        status["decisive_check_passed"] = result.get("decisive_check_passed") is True
        status["outcome"] = result.get("outcome")
        success = status["scientific_status"] == "complete" and status["decisive_check_passed"]
        # Reauthenticate immutable source bytes after the entire calculation.
        final_manifest, unused_task = authenticate()
        status["loaded_modules"] = authenticate_loaded_modules(final_manifest)
        status["inputs_unchanged_at_end"] = True
    except BaseException as error:
        success = False
        status["scientific_status"] = "unknown"
        status["decisive_check_passed"] = False
        status["failure_type"] = type(error).__name__
        status["failure"] = str(error)
        status["traceback"] = traceback.format_exc()
        print(status["traceback"], file=sys.stderr, flush=True)
    status["verified_output_ready_boottime_ns"] = time.clock_gettime_ns(time.CLOCK_BOOTTIME)
    status["scientific_points_awarded"] = 0
    write_json(WORK / "RUNTIME_RESULT.json", status)
    try:
        archive()
    except BaseException:
        traceback.print_exc()
        return 2
    return 0 if success and status["scientific_status"] == "complete" and status["decisive_check_passed"] is True else 1


if __name__ == "__main__":
    raise SystemExit(main())
