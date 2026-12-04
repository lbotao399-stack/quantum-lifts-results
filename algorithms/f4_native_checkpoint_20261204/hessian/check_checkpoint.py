"""Check native exterior checkpoint rejection without mutating published data."""
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def digest(obj):
    return sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def main():
    controls = []
    original = json.loads((HERE / "results/receipt.json").read_text())
    for kind in ("receipt_checksum", "binary_block_checksum"):
        with tempfile.TemporaryDirectory(prefix="f4-hessian-corrupt-") as directory:
            target = Path(directory) / "result"
            shutil.copytree(HERE / "results", target)
            receipt = json.loads(json.dumps(original))
            if kind == "receipt_checksum":
                receipt["actions"]["0"][0] += 1
                expected = "checkpoint payload failed its integrity checksum"
            else:
                receipt["status"] = "deliberately_interrupted"
                receipt.pop("checkpoint_sha256")
                receipt["checkpoint_sha256"] = digest(receipt)
                block = target / receipt["blocks"]["0:0"]["file"]
                raw = bytearray(block.read_bytes())
                raw[-1] ^= 1
                block.write_bytes(raw)
                expected = "saved native block failed its integrity checksum"
            (target / "receipt.json").write_text(json.dumps(receipt, sort_keys=True) + "\n")
            before = {p.name: sha256(p.read_bytes()).hexdigest() for p in target.iterdir() if p.is_file()}
            process = subprocess.run([sys.executable, "-B", str(HERE / "run.py"),
                "--output", str(target)], env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"),
                capture_output=True, text=True, timeout=30, check=False)
            after = {p.name: sha256(p.read_bytes()).hexdigest() for p in target.iterdir() if p.is_file()}
            assert process.returncode != 0 and expected in process.stderr and before == after
            controls.append({"kind": kind, "rejected": True, "all_input_files_unchanged": True,
                "return_code": process.returncode, "expected_error": expected,
                "input_file_count": len(before)})
    result = {"schema": "f4-exterior-checkpoint-corruption-controls-v1", "passed": True,
        "original_receipt_sha256": sha256((HERE / "results/receipt.json").read_bytes()).hexdigest(),
        "scientific_sha256": original["scientific_sha256"], "controls": controls, "points_claimed": 0}
    (HERE / "checkpoint-controls.json").write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
