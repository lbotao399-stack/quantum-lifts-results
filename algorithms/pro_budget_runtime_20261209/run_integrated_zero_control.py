"""Run one published zero control through the unchanged bounded runtime.

This outer driver is infrastructure validation only. Both fresh mathematical
production and its independent full replay run inside the resource envelope.
No archived answer packet is admitted to either worker.
"""
from __future__ import annotations

from pathlib import Path
import argparse
import hashlib
import json
import os
import resource
import signal
import subprocess
import sys
import time


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, value):
    path = Path(path)
    if path.exists():
        raise FileExistsError("Preserve the previous control record: " + str(path))
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def run(registration_path, output, generic_commit):
    registration_path, output = Path(registration_path).resolve(), Path(output).resolve()
    registration = json.loads(registration_path.read_text())
    require(registration.get("schema") == "integrated-bounded-known-zero-control-registration-v1",
            "This driver accepts only its fixed prospective old-control registration.")
    require(len(generic_commit) == 40 and all(character in "0123456789abcdef" for character in generic_commit),
            "Supply the exact public source-freeze commit.")
    require(output.is_relative_to(ROOT) and not output.exists(), "Use a fresh repository control directory.")
    manifest_path = ROOT / registration["source_manifest"]["path"]
    require(digest(manifest_path) == registration["source_manifest"]["sha256"], "The complete source map changed.")
    manifest = json.loads(manifest_path.read_text())
    for path, checksum in manifest["sources"].items():
        require(digest(ROOT / path) == checksum, "A frozen old-control source changed: " + path)
    require(manifest["sources"].get(str(Path(__file__).resolve().relative_to(ROOT))) == digest(__file__),
            "The outer control driver is not frozen.")
    input_path = ROOT / registration["input"]["path"]
    require(digest(input_path) == registration["input"]["sha256"], "The fixed old degree input changed.")
    task = json.loads(input_path.read_text())
    require({key: task[key] for key in ("group", "rank", "weight", "source_length")}
            == registration["known_domain"], "The registered old-control domain changed.")
    output.mkdir(parents=True)
    workspace = output / "trial"
    production_root = workspace / "artifacts/production-stage"
    production = production_root / "complete"
    review_root = workspace / "artifacts/review-stage"
    review_path = review_root / "quotient-review.json"
    runtime = ROOT / registration["runtime"]
    limits = registration["limits"]
    environment = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                       NUMEXPR_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    child_start = resource.getrusage(resource.RUSAGE_CHILDREN)
    result = {"schema": "integrated-bounded-known-zero-control-v1", "passed": False,
              "registration_sha256": digest(registration_path), "source_manifest_sha256": digest(manifest_path),
              "generic_commit": generic_commit, "known_domain": registration["known_domain"],
              "commands": [], "new_unknown_window_disclosed": False, "archived_answer_packets_admitted": False,
              "Pro_budget_trial_claim": False, "novelty_claim": False, "score_claim": 0,
              "scope": "One already published zero control, freshly produced and independently replayed inside the bounded runtime; no unknown discovery or score acceptance."}
    write(output / "START.json", {key: value for key, value in result.items() if key != "commands"})

    def invoke(label, arguments, timeout):
        command = [sys.executable, "-B", str(runtime), *map(str, arguments)]
        wall = time.monotonic_ns()
        timed_out = False
        with (output / (label + ".log")).open("w") as log:
            process = subprocess.Popen(command, cwd=ROOT, env=environment, stdout=log,
                                       stderr=subprocess.STDOUT, start_new_session=True)
            try:
                exit_code = process.wait(timeout=timeout)
            except subprocess.TimeoutExpired:
                timed_out = True
                os.killpg(process.pid, signal.SIGKILL)
                exit_code = process.wait()
        result["commands"].append({"label": label, "command": command, "exit_code": exit_code,
                                   "outer_timeout": timed_out, "wall_ns": time.monotonic_ns() - wall,
                                   "log_sha256": digest(output / (label + ".log"))})
        return exit_code

    begun, finalized = False, False
    try:
        require(invoke("01-start", ["start", "--workspace", workspace, "--source-manifest", manifest_path,
            "--wall-seconds", limits["wall_seconds"], "--cpu-seconds", limits["cpu_seconds"],
            "--memory-mib", limits["memory_mib"], "--controller-memory-mib", limits["controller_memory_mib"],
            "--disk-mib", limits["disk_mib"], "--generic-commit", generic_commit], 90) == 0,
            "The bounded runtime start command failed.")
        begun = True
        require(invoke("02-production", ["run", "--workspace", workspace, "--stage", "known-zero-production",
            "--timeout-seconds", limits["stage_wall_seconds"], "--worker-cpu-seconds", limits["stage_CPU_seconds"],
            "--write-root", production_root, "--", ROOT / registration["producer"],
            "--input", input_path, "--output", production], limits["stage_wall_seconds"] + 90) == 0,
            "The full old zero producer was not accepted by the bounded runtime.")
        require(invoke("03-independent-review", ["run", "--workspace", workspace, "--stage", "known-zero-independent-review",
            "--timeout-seconds", limits["stage_wall_seconds"], "--worker-cpu-seconds", limits["stage_CPU_seconds"],
            "--write-root", review_root, "--", ROOT / registration["independent_reviewer"],
            "--source", production / "source-identities", "--target", production / "target-identities",
            "--quotient", production / "quotient", "--out", review_path], limits["stage_wall_seconds"] + 90) == 0,
            "The independent full old zero replay was not accepted by the bounded runtime.")
        require(invoke("04-finish", ["finish", "--workspace", workspace], 90) == 0,
                "The bounded runtime finish command failed.")
        finalized = True
        state = json.loads((workspace / "TRIAL.json").read_text())
        producer = json.loads((production / "pipeline-receipt.json").read_text())
        peer = json.loads(review_path.read_text())
        require(state["status"] == "finished" and state["resource_compliant"] is True
                and state["source_files_unchanged"] is True and state["artifacts_unchanged"] is True,
                "The finalized runtime state is not accepted and immutable.")
        require(len(state["stages"]) == 2, "The integrated control must contain exactly two stages.")
        for stage in state["stages"]:
            require(stage["accepted"] is True and stage["status"] == "accepted" and stage["exit_code"] == 0
                    and not stage["policy_blocks"] and stage["violation"] is None,
                    "An integrated worker stage was not fully accepted.")
            handshake = stage["worker_handshake"]
            require(handshake["isolation"]["enabled"] is True
                    and handshake["isolation"]["new_processes"] == "denied"
                    and handshake["isolation"]["resource_limit_changes"] == "denied",
                    "The native worker process isolation was not active.")
            budget = handshake["strict_file_budget"]
            require(budget["maximum_regular_file_paths"] == 144 and budget["hard_per_file_bytes"] == 67108864
                    and budget["aggregate_file_bytes_upper_bound"] == 9663676416,
                    "The unchanged strict file bound was not active.")
            audit = workspace / "stages" / stage["identifier"]
            before = json.loads((audit / "run_start.json").read_text())
            after = json.loads((audit / "run_receipt.json").read_text())
            require(before["status"] == "reserved" and before["accepted"] is False
                    and before["command"] == stage["command"] and after == stage,
                    "The prospective stage reservation or complete final record disagrees.")
        require(producer["passed"] is True and peer["passed"] is True
                and peer["complete_even_highest_weight_sector_all_fermion_degrees"] is True
                and not peer["authenticated_historical_full_schema_inputs"],
                "The fresh complete native production or independent replay did not pass.")
        for key, expected in registration["expected_producer"].items():
            require(producer[key] == expected, "The old producer comparison differs: " + key)
        for key, expected in registration["expected_independent_review"].items():
            require(peer[key] == expected, "The old independent comparison differs: " + key)
        for label, path in (("source", production / "source-identities/identity_packet.json.gz"),
                            ("target", production / "target-identities/identity_packet.json.gz"),
                            ("quotient", production / "quotient/quotient_packet.json.gz")):
            require(peer["packet_sha256"][label] == digest(path), "The fresh complete review input binding differs.")
        require(producer["quotient_packet_sha256"] == peer["packet_sha256"]["quotient"],
                "The full producer and independent review are bound to different quotients.")
        files = [path for path in workspace.rglob("*") if path.is_file()]
        require(len(files) <= 144 and all(path.stat().st_size <= 67108864 for path in files),
                "The final complete workspace exceeds the strict file inventory.")
        result.update(passed=True, runtime_status=state["status"], resource_compliant=True,
            all_start_reservations_bound=True, all_worker_policy_logs_empty=True,
            all_native_process_and_file_guards_active=True,
            full_identity_dimensions=[producer["source_identity_dimension"], producer["target_identity_dimension"]],
            fortuitous_dimension=producer["fortuitous_dimension"],
            complete_independent_review_passed=True, runtime_stage_count=len(state["stages"]),
            runtime_cpu_seconds_charged_upper_bound=state["cpu_seconds_charged_upper_bound"],
            runtime_elapsed_wall_ns=state["elapsed_wall_ns"],
            strict_file_budget=state["strict_file_budget"],
            complete_workspace_regular_files=len(files),
            complete_workspace_bytes=sum(path.stat().st_size for path in files),
            complete_workspace_maximum_file_bytes=max((path.stat().st_size for path in files), default=0))
    except Exception as error:
        result.update(error_type=type(error).__name__, error=str(error))
        if begun and not finalized:
            try:
                result["failure_finalization_exit_code"] = invoke("05-finish-after-failure", ["finish", "--workspace", workspace], 90)
            except Exception as final_error:
                result["failure_finalization_error"] = {"type": type(final_error).__name__, "message": str(final_error)}
        raise
    finally:
        child_end = resource.getrusage(resource.RUSAGE_CHILDREN)
        result.update(outer_wall_ns=time.monotonic_ns() - started, outer_driver_CPU_ns=time.process_time_ns() - cpu,
            outer_children_CPU_seconds=(child_end.ru_utime + child_end.ru_stime - child_start.ru_utime - child_start.ru_stime),
            source_files_unchanged=all(digest(ROOT / path) == checksum for path, checksum in manifest["sources"].items()),
            output_sha256={str(path.relative_to(output)): digest(path) for path in sorted(output.rglob("*")) if path.is_file()})
        write(output / "control-receipt.json", result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registration", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--generic-commit", required=True)
    arguments = parser.parse_args()
    receipt = run(arguments.registration, arguments.output, arguments.generic_commit)
    print(json.dumps({key: receipt[key] for key in ("passed", "full_identity_dimensions", "fortuitous_dimension", "runtime_cpu_seconds_charged_upper_bound", "runtime_elapsed_wall_ns")}))
