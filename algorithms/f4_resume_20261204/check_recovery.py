"""Check fresh/resumed equality and reject a corrupted saved checkpoint."""
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from verify_receipt import verify


def main():
    root = Path(__file__).resolve().parent
    first = verify(root / "receipt.json", root)
    second = verify(root / "fresh-replay.json", root)
    if first["scientific_sha256"] != second["scientific_sha256"]:
        raise ArithmeticError("fresh and restarted mathematical output differ")
    restarted = json.loads((root / "receipt.json").read_text())
    if restarted["resume_count"] != 1 or len(restarted["stages"]) != 2:
        raise ValueError("the advertised deliberate restart is missing")
    if restarted["stages"][0]["status"] != "deliberately_interrupted" or restarted["stages"][0]["last_completed_unit"] != 2:
        raise ValueError("the first process did not stop after two complete gradients")
    with TemporaryDirectory(prefix="f4-checkpoint-negative-") as directory:
        corrupted = json.loads((root / "receipt.json").read_text())
        corrupted["gradients"]["0"]["coordinates"][0][0] ^= 1
        path = Path(directory) / "corrupted.json"
        path.write_text(json.dumps(corrupted) + "\n")
        before = sha256(path.read_bytes()).hexdigest()
        environment = {**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}
        run = subprocess.run([sys.executable, "-B", str(root / "run_control.py"), "--output", str(path)],
                             capture_output=True, text=True, env=environment)
        if run.returncode == 0 or "checkpoint payload failed its integrity checksum" not in run.stderr:
            raise ArithmeticError("the runner accepted corruption or failed for an unrelated reason")
        if sha256(path.read_bytes()).hexdigest() != before:
            raise ArithmeticError("a rejected checkpoint was modified")
        negative = {"rejected": True, "exit_status": run.returncode,
                    "reason": "checkpoint payload failed its integrity checksum",
                    "attempted_cochain_evaluations": 0, "rejected_file_unchanged": True}
    result = {"schema": "f4-opened-colour-recovery-comparison-v1", "passed": True,
              "fresh_and_resumed_scientific_sha256": first["scientific_sha256"],
              "registered_units_per_run": 376, "coordinates_per_run": 2496,
              "deliberate_stop_after_units": 2, "resume_count": 1,
              "corrupted_checkpoint": negative, "points_claimed": 0}
    (root / "recovery-check.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
