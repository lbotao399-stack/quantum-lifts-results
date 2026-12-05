"""Independent corruption controls for the frozen native-bank checkpoints."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def file_hashes(directory):
    return {str(path.relative_to(directory)): sha256(path.read_bytes()).hexdigest()
            for path in directory.rglob("*") if path.is_file()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--initial", type=Path, default=HERE / "initial-checkpoint")
    parser.add_argument("--out", type=Path, default=HERE / "checkpoint-controls.json")
    args = parser.parse_args()
    initial = json.loads((args.initial / "receipt.json").read_text())
    assert initial["status"] == "deliberately_interrupted" and initial["completed_candidates"] == 2
    controls = [
        ("receipt_change", "checkpoint checksum or registration differs"),
        ("rechecksummed_wrong_schedule", "checkpoint schedule or phase differs"),
        ("rechecksummed_wrong_prefix", "checkpoint is not the exact registered candidate prefix"),
        ("binary_vector_change", "saved native vector block checksum differs"),
        ("inverse_certificate_change", "saved rank certificate checksum differs"),
    ]
    outcomes = []
    with tempfile.TemporaryDirectory(prefix="f4-native-bank-guards-") as directory:
        root = Path(directory)
        for name, expected in controls:
            target_root = root / name
            target = target_root / "primary"
            shutil.copytree(args.initial, target)
            path = target / "receipt.json"
            value = json.loads(path.read_text())
            if name == "receipt_change":
                value["completed_candidates"] = 3
            elif name == "rechecksummed_wrong_schedule":
                value["schedule"][0], value["schedule"][1] = value["schedule"][1], value["schedule"][0]
            elif name == "rechecksummed_wrong_prefix":
                value["batches"][0]["candidate_ids"][0] = 17
            elif name == "binary_vector_change":
                binary = target / value["batches"][0]["file"]
                payload = bytearray(binary.read_bytes()); payload[len(payload) // 2] ^= 1
                binary.write_bytes(payload)
            elif name == "inverse_certificate_change":
                binary = target / value["certificate"]["inverse"]["file"]
                payload = bytearray(binary.read_bytes()); payload[len(payload) // 2] ^= 1
                binary.write_bytes(payload)
            if name.startswith("rechecksummed_"):
                value.pop("checkpoint_sha256")
                value["checkpoint_sha256"] = digest(value)
            path.write_text(json.dumps(value, sort_keys=True, indent=2) + "\n")
            before = file_hashes(target_root)
            build = root / (name + "-build")
            process = subprocess.run([sys.executable, str(HERE / "run.py"), "--output", str(target_root),
                                      "--build-directory", str(build)], capture_output=True, text=True, timeout=30)
            after = file_hashes(target_root)
            assert process.returncode != 0 and expected in process.stderr, (name, process.stderr)
            assert before == after and not build.exists()
            outcomes.append({"control": name, "passed": True, "exit_code": process.returncode,
                             "expected_rejection": expected, "unchanged_files": len(before),
                             "directory_digest_before": digest(before), "directory_digest_after": digest(after),
                             "numerical_build_directory_created": False})
    result = {"schema": "f4-native-bank-checkpoint-corruption-controls-v1", "passed": True,
              "initial_checkpoint_sha256": initial["checkpoint_sha256"], "controls": outcomes,
              "scope": "All five altered checkpoints rejected before numerical imports or compilation, with every copied file unchanged."}
    args.out.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(json.dumps(result, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
