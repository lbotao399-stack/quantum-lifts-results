"""Stdlib audit of all four factorized native exterior matrices."""
from array import array
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import random
import sys

HERE = Path(__file__).resolve().parent


def digest(obj):
    return sha256(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def verify(directory):
    receipt_path = directory / "receipt.json"
    result = json.loads(receipt_path.read_text())
    checkpoint = result.pop("checkpoint_sha256")
    assert checkpoint == digest(result)
    registration_path = HERE / "registration.json"
    assert result["registration_sha256"] == sha256(registration_path.read_bytes()).hexdigest()
    for name, expected in json.loads(registration_path.read_text())["files"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    assert result["status"] == "complete" and result["points_claimed"] == 0 and not result["complete_C04"]
    cases = [(1009, 202612042, "pilot9", 1), (1013, 202612042, "pilot9", 3),
             (1009, 202612043, "pilot13", None), (1013, 202612043, "pilot9_even_spectator", None)]
    assert len(result["cases"]) == 4
    summaries = []
    for case, (prime, seed, recipe, prior) in enumerate(cases):
        row = result["cases"][case]
        assert (row["case"], row["prime"], row["first_jet_seed"], row["recipe"], row["prior_case"]) == (case, prime, seed, recipe, prior)
        blob = (directory / row["file"]).read_bytes()
        assert sha256(blob).hexdigest() == row["file_sha256"]
        raw = gzip.decompress(blob)
        assert len(raw) == 194688 and sha256(raw).hexdigest() == row["matrix_residue_sha256"]
        values = array("H")
        values.frombytes(raw)
        if sys.byteorder != "little":
            values.byteswap()
        assert len(values) == 97344 and all(v < prime for v in values)
        assert sum(v != 0 for v in values) == row["nonzero_entries"] > 0
        for a in range(312):
            assert values[a * 312 + a] == 0
            for b in range(a + 1, 312):
                assert (values[a * 312 + b] + values[b * 312 + a]) % prime == 0
        assert (row["diagonal_checks"], row["independent_off_diagonal_skew_checks"]) == (312, 48516)
        if prior is not None:
            reference = b"".join(gzip.decompress((HERE.parent / f"results/case-{prior}-pair-{pair}.u16.gz").read_bytes()) for pair in range(6))
            assert raw == reference
        assert row["complete_entry_comparisons"] == 97344
        assert len(row["scalar_checks"]) == 64
        for k, check in enumerate(row["scalar_checks"]):
            a, b = (53 * k + 17) % 312, (97 * k + 29) % 312
            assert check == {"row": a, "column": b, "value": values[a * 312 + b]}
        rng = random.Random(seed)
        coefficients = [[rng.randrange(-3, 4) for _ in range(52)] for _ in range(20)]
        first = [v for block in coefficients[4:16:2] for v in block]
        second = [v for block in coefficients[5:16:2] for v in block]
        source = sum(first[a] * values[a * 312 + b] * second[b] for a in range(312) for b in range(312)) % prime
        assert source == row["generic_source"]
        summaries.append({"case": case, "prime": prime, "matrix_sha256": row["matrix_residue_sha256"],
            "native_entries": 97344, "nonzero_entries": row["nonzero_entries"],
            "full_previous_matrix_comparison": prior is not None,
            "fresh_complete_row_construction": prior is None})
    scientific = [{key: row[key] for key in row if not key.endswith("cpu_seconds")} for row in result["cases"]]
    assert digest(scientific) == result["scientific_sha256"]
    assert result["total_process_cpu_seconds"] <= 600 and result["peak_resident_memory_bytes"] <= 2147483648
    assert result["resume_count"] == len(result["stages"]) - 1
    return {"schema": "f4-separated-odd-traces-receipt-audit-v1", "passed": True,
        "receipt_sha256": sha256(receipt_path.read_bytes()).hexdigest(),
        "scientific_sha256": result["scientific_sha256"], "full_entry_comparisons": 389376,
        "literal_scalar_comparisons": 256, "generic_source_checks": 4,
        "independent_off_diagonal_checks_per_case": 48516, "diagonal_checks_per_case": 312,
        "cases": summaries, "points_claimed": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    answer = verify(args.directory)
    if args.out:
        args.out.write_text(json.dumps(answer, indent=2, sort_keys=True) + "\n")
    print(json.dumps(answer, sort_keys=True))
