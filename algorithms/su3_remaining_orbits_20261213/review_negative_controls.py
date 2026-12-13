"""Exercise both native Ward command-line exits on a genuine altered symbol.

The negative control doubles only the two-loop Grassmann kernel in memory,
leaving every pinned file and the first-order packet unchanged. The unchanged
CLI then computes a nonzero exact defect and must preserve it and fail.
The full degree-seven positive controls run through the same entry points.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
RUNTIME = ROOT / "algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work"
INJECTION = r'''
from pathlib import Path
import runpy, sys
root, driver, output = map(Path, sys.argv[1:])
runtime = root / "algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work"
sys.path[:0] = [str(runtime / "so8-bmn/vendor"), str(runtime / "so8-protected"), str(runtime / "upstream")]
import q2d_exact
original = q2d_exact.triple_rule
def doubled(*args):
    return tuple((2 * coefficient, left, right) for coefficient, left, right in original(*args))
q2d_exact.triple_rule = doubled
sys.argv = [str(driver), "--degree", "7", "--seconds", "30", "--output", str(output)]
runpy.run_path(str(driver), run_name="__main__")
'''


def run():
    records = []
    with TemporaryDirectory(prefix="ward-cli-negative-review-") as temp:
        temp = Path(temp)
        for engine in ("second_probe", "independent_probe"):
            driver = ROOT / f"algorithms/su3_ward_next_20261213/{engine}.py"
            for altered in (False, True):
                output = temp / f"{engine}-{altered}.json"
                command = [sys.executable, "-B", str(driver), "--degree", "7", "--seconds", "30", "--output", str(output)]
                if altered:
                    command = [sys.executable, "-B", "-c", INJECTION, str(ROOT), str(driver), str(output)]
                process = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, timeout=40)
                if not output.is_file():
                    raise AssertionError((engine, altered, process.returncode, process.stderr))
                receipt = json.loads(output.read_bytes())
                expected = "nonzero_native_defect" if altered else "complete_zero"
                assert receipt["status"] == expected, receipt
                assert process.returncode == int(altered), (engine, altered, process.returncode)
                if altered:
                    assert len(receipt["residual_and_four_composites"]) == 5
                    assert receipt["residual_and_four_composites"][0]
                    assert "input" in receipt or "defect_input" in receipt
                records.append({
                    "engine": engine,
                    "alteration": "double Q2 theta coefficient in memory" if altered else None,
                    "exit_code": process.returncode,
                    "status": receipt["status"],
                    "counts": receipt["counts"],
                    "driver_sha256": sha256(driver.read_bytes()).hexdigest(),
                    "first_packet_sha256": receipt["first_packet_sha256"],
                    "composite_coefficient_sha256": receipt["composite_coefficient_sha256"],
                    **({"input": receipt.get("input", receipt.get("defect_input")),
                        "residual_and_four_composites": receipt["residual_and_four_composites"]} if altered else {}),
                })
    return {"scope": "degree-seven CLI control only; no new Ward-domain or score claim",
            "development_attempt": "An initial degree-five Q2-doubling control remained zero because both Q2 composites vanish in that domain; it did not exercise the negative exit. Degree seven includes nonzero Q2 composites.",
            "controls": records, "score_change": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = run()
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"controls": [{key: row[key] for key in ("engine", "alteration", "exit_code", "status", "counts")} for row in report["controls"]], "score_change": 0}, indent=2))
