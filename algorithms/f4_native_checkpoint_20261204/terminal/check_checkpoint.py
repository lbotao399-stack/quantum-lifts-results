"""Verify that damaged terminal checkpoints fail before scientific evaluation."""
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def main():
    original = json.loads((HERE / "receipt.json").read_text())
    reports = []
    with tempfile.TemporaryDirectory(prefix="f4-terminal-checkpoint-") as folder:
        folder = Path(folder)
        for name in ("scientific_coefficient", "schedule_prefix"):
            changed = json.loads(json.dumps(original))
            changed["status"] = "checkpointed"
            if name == "scientific_coefficient":
                changed["receipt_sha256"] = digest({k: v for k, v in changed.items() if k != "receipt_sha256"})
                changed["opened"]["0"]["first_jet_coordinates"][0][0] += 1
                expected = "checkpoint checksum mismatch"
            else:
                changed["completed_units"][0][0] = "not_a_registered_unit"
                changed["receipt_sha256"] = digest({k: v for k, v in changed.items() if k != "receipt_sha256"})
                expected = "exact registered schedule prefix"
            path = folder / (name + ".json")
            path.write_text(json.dumps(changed, sort_keys=True, indent=2) + "\n")
            before = sha256(path.read_bytes()).hexdigest()
            run = subprocess.run([sys.executable, "-B", str(HERE / "run.py"),
                                  "--output", str(path), "--max-units", "1"],
                                 env={**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
                                 capture_output=True, text=True, timeout=30)
            assert run.returncode != 0 and expected in run.stderr
            assert sha256(path.read_bytes()).hexdigest() == before
            reports.append({"case": name, "exit_code": run.returncode,
                            "rejected_for": expected, "checkpoint_unchanged": True,
                            "before_scientific_import": True})
    result = {"passed": True, "controls": reports, "points_claimed": 0,
              "scope": "Accidental coefficient corruption and a rechecksummed invalid schedule are rejected; checksum files are not cryptographic signatures."}
    (HERE / "checkpoint-controls.json").write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(json.dumps(result, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
