"""Write the prospective old-control registration; generate no task data."""
from pathlib import Path
import hashlib
import json
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE = "18039d8a5d8ba91807a5bc9922ebef3dcf60e295"
CONTROLS = ROOT / "algorithms/discovery_identity_20261205/controls"


def pin(path, committed=False):
    raw = path.read_bytes()
    relative = path.relative_to(ROOT).as_posix()
    if committed:
        expected = subprocess.check_output(["git", "--no-replace-objects", "show", BASE + ":" + relative], cwd=ROOT)
        if raw != expected:
            raise ValueError("An authenticated historical input differs: " + relative)
    return {"path": relative, "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()}


def main():
    output = HERE / "CONTROL_REGISTER.json"
    if output.exists():
        raise ValueError("Preserve the existing prospective registration")
    cases = [
        {"name": "historical-negative", "source": "small-full", "target": "negative-target-full",
         "quotient": "negative-quotient", "known_outcome": "zero"},
        {"name": "historical-positive", "source": "positive-source-full", "target": "positive-target-full",
         "quotient": "positive-quotient", "known_outcome": "positive"},
    ]
    inputs = []
    for case in cases:
        for kind in ("source", "target", "quotient"):
            directory = CONTROLS / case[kind]
            for name in ("receipt.json", "quotient_packet.json.gz" if kind == "quotient" else "identity_packet.json.gz"):
                inputs.append(pin(directory / name, True))
        case["weight"] = json.loads((CONTROLS / case["source"] / "receipt.json").read_bytes())["weight"]
    sources = [pin(HERE / name) for name in ("full_identity_review.py", "register_controls.py", "README.md")]
    sources.extend(pin(ROOT / path, True) for path in (
        "algorithms/native_solver_20261204/sp3_verify.py",
        "algorithms/symplectic_independent_20261204/characters.py"))
    value = {
        "schema": "complete-independent-identity-historical-controls-v1",
        "scientific_base_commit": BASE,
        "state": "Prospectively fixed old-answer replay; no unknown task is selected or evaluated",
        "cases": cases, "input_pins": inputs, "source_pins": sources,
        "requirements": ["complete literal identity spaces", "all independent highest directions",
                         "all Q0 and Cartan equations", "full exact quotient and separating pairings"],
        "failed_replays_preserved": True, "new_scientific_points": 0,
    }
    output.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"registration": str(output), "sha256": hashlib.sha256(output.read_bytes()).hexdigest(),
                      "cases": len(cases), "historical_input_files": len(inputs)}))


if __name__ == "__main__":
    main()
