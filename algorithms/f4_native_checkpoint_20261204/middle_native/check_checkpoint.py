"""Reject corrupted/rescheduled checkpoints before any numerical work."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--initial", type=Path, default=HERE / "recovery-checkpoint.json")
    parser.add_argument("--completed", type=Path, default=HERE / "receipt.json")
    parser.add_argument("--out", type=Path, default=HERE / "checkpoint-controls.json")
    args = parser.parse_args()
    initial = json.loads(args.initial.read_text())
    assert initial["status"] == "deliberately_interrupted" and len(initial["cases"]) == 2
    completed = json.loads(args.completed.read_text())
    assert completed["status"] == "complete" and completed["resume_count"] == 1
    assert completed["cases"][:2] == initial["cases"]
    outcomes = []
    with tempfile.TemporaryDirectory(prefix="f4-compiled-opening-guards-") as directory:
        directory = Path(directory)
        for control, expected in (
            ("changed_coordinate", "checkpoint checksum or registration differs"),
            ("rechecksummed_wrong_schedule", "checkpoint does not match the registered case prefix"),
            ("rechecksummed_wrong_vector", "saved native vector checksum differs"),
            ("completed_immutable", "completed receipt is immutable"),
        ):
            value = json.loads(json.dumps(completed if control == "completed_immutable" else initial))
            if control in ("changed_coordinate", "rechecksummed_wrong_vector"):
                vector = value["cases"][0]["coordinates"]
                vector[0][0] = (vector[0][0] + 1) % value["cases"][0]["specification"]["prime"]
            if control == "rechecksummed_wrong_schedule":
                value["cases"][0]["specification"]["seed"] += 1
            if control.startswith("rechecksummed_"):
                value.pop("checkpoint_sha256")
                value["checkpoint_sha256"] = digest(value)
            target = directory / (control + ".json")
            target.write_text(json.dumps(value, sort_keys=True, indent=2) + "\n")
            before = sha256(target.read_bytes()).hexdigest()
            build_directory = directory / (control + "-build")
            process = subprocess.run([sys.executable, str(HERE / "run.py"), "--output", str(target),
                                      "--build-directory", str(build_directory)],
                                     capture_output=True, text=True, timeout=30)
            after = sha256(target.read_bytes()).hexdigest()
            assert process.returncode != 0 and expected in process.stderr
            assert before == after and not build_directory.exists()
            outcomes.append({"control": control, "passed": True, "exit_code": process.returncode,
                             "expected_rejection": expected, "file_sha256_before": before,
                             "file_sha256_after": after, "numerical_build_directory_created": False})
    result = {"schema": "f4-compiled-native-opening-checkpoint-controls-v1", "passed": True,
              "initial_checkpoint_file_sha256": sha256(args.initial.read_bytes()).hexdigest(),
              "completed_receipt_file_sha256": sha256(args.completed.read_bytes()).hexdigest(),
              "actual_resume_preserved_first_two_cases": True, "controls": outcomes}
    args.out.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(json.dumps(result, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
