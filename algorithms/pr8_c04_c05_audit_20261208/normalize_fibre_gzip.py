"""Normalize only the OS byte of the released full-support F4 example.

The original writer, archived mathematical data, hash pins and timing packet
are unchanged. This adapter accepts only the frozen example's exact plaintext
and deflate stream. It does not solve equations or recompress the certificate.
"""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PACKET = ROOT / "algorithms/f4_exterior_covariants_20261205"
ARCHIVED_SHA256 = "ef7fc0548adae35f024e40b736057ec6aee512b969c03a523bd6ff7be03bce4c"
PLAINTEXT_SHA256 = "84f89fe017ff3b47409e8b1268d71ff0f799f3f3714a61dd47186cc827f42bd7"
WRITER_SHA256 = "970e91a980f6fb6858d363cd24d5b25fc7616166ddc60bf88e73d356a49f56ea"
EXPECTED_PREFIX = bytes.fromhex("1f8b08000000000000")


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def normalize(solved):
    path = solved / "pivot-solution.json.gz"
    status_path = solved / "result.json"
    raw = path.read_bytes()
    status = json.loads(status_path.read_bytes())
    frozen = (PACKET / "data/integral/pivot-solution.json.gz").read_bytes()
    require(sha256((PACKET / "solve_fibre.py").read_bytes()).hexdigest() == WRITER_SHA256,
            "The original scientific writer or historical timing pin changed")
    require(sha256(frozen).hexdigest() == ARCHIVED_SHA256, "The archived compressed certificate changed")
    require(len(raw) > 18 and raw[:9] == frozen[:9] == EXPECTED_PREFIX and raw[9] in (3, 255)
            and frozen[9] == 255, "Unexpected gzip header, flags, timestamp or OS byte")
    before = sha256(raw).hexdigest()
    require(status["solution_sha256"] == before, "The original solve receipt does not authenticate its output")
    require(status["inputs"]["input"] == sha256((PACKET / "data/integral/all-free.json").read_bytes()).hexdigest(),
            "This adapter is restricted to the frozen all-free assignment")
    plain = gzip.decompress(raw)
    require(sha256(plain).hexdigest() == PLAINTEXT_SHA256 and plain == gzip.decompress(frozen),
            "The mathematical solution differs from the archived example")
    canonical = raw[:9] + b"\xff" + raw[10:]
    require(canonical == frozen and sha256(canonical).hexdigest() == ARCHIVED_SHA256,
            "The discrepancy is not confined to the gzip OS byte")
    require(gzip.decompress(canonical) == plain, "Normalization changed the mathematical payload")
    if raw != canonical:
        temporary = path.with_suffix(".normalizing")
        temporary.write_bytes(canonical)
        temporary.replace(path)
        status["solution_sha256"] = ARCHIVED_SHA256
        temporary = status_path.with_suffix(".normalizing")
        temporary.write_text(json.dumps(status, indent=2) + "\n")
        temporary.replace(status_path)
    return {"schema": "f4-gzip-portability-v2", "original_writer_sha256": WRITER_SHA256,
            "original_writer_unchanged": True, "input_header": raw[:10].hex(),
            "output_header": canonical[:10].hex(), "modified_byte_positions": [] if raw == canonical else [9],
            "original_fresh_compressed_sha256": before, "archived_compressed_sha256": ARCHIVED_SHA256,
            "normalized_compressed_sha256": sha256(path.read_bytes()).hexdigest(),
            "plaintext_sha256": PLAINTEXT_SHA256, "plaintext_preserved_exactly": True,
            "normalized_bytes_equal_archive": True, "archived_certificate_modified": False,
            "historical_timing_packet_modified": False, "numerical_solve_repeated": False,
            "new_performance_claim": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solved", type=Path, required=True)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    result = normalize(args.solved)
    if args.write:
        args.write.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))
