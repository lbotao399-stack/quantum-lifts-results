"""Require corrupt checkpoints to fail unchanged before any new evaluation."""
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def digest(obj):
    return sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def main():
    receipt = json.loads((HERE / "receipt.json").read_text())
    environment = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    controls = []
    with tempfile.TemporaryDirectory(prefix="f4-third-corrupt-") as directory:
        for kind in ("payload_checksum", "schedule_prefix"):
            bad = json.loads(json.dumps(receipt))
            if kind == "payload_checksum":
                bad["opened"]["0"]["third_jet_coordinates"][0][0] += 1
                expected = "checkpoint payload failed its integrity checksum"
            else:
                bad["status"] = "deliberately_interrupted"
                bad["completed_units"][0][0] = "not_a_registered_unit"
                bad.pop("checkpoint_sha256")
                bad["checkpoint_sha256"] = digest(bad)
                expected = "checkpoint does not contain the exact frozen prefix"
            path = Path(directory) / (kind + ".json")
            path.write_text(json.dumps(bad, sort_keys=True) + "\n")
            before = sha256(path.read_bytes()).hexdigest()
            process = subprocess.run([sys.executable, "-B", str(HERE / "run.py"),
                "--output", str(path)], env=environment, capture_output=True, text=True,
                timeout=30, check=False)
            after = sha256(path.read_bytes()).hexdigest()
            assert process.returncode != 0 and expected in process.stderr
            assert before == after
            controls.append({"kind": kind, "rejected": True, "file_unchanged": True,
                "return_code": process.returncode, "expected_error": expected,
                "payload_sha256_before_and_after": before})
    result = {"schema": "f4-third-jet-checkpoint-rejection-controls-v1", "passed": True,
        "original_receipt_sha256": sha256((HERE / "receipt.json").read_bytes()).hexdigest(),
        "scientific_sha256": receipt["scientific_sha256"], "controls": controls,
        "points_claimed": 0}
    (HERE / "checkpoint-controls.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
