#!/usr/bin/env python3
"""Independently decode every record and recheck every rational interval.

Only the standard library is used. This imports neither the generator, the
floating certificate, the production record codec nor its binomial routine.
"""
import argparse
import base64
from fractions import Fraction
import gzip
import hashlib
import json
import math
from pathlib import Path, PurePosixPath
import re
import struct
import sys

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "Duplicate JSON field: " + key)
        result[key] = value
    return result


def binary64_array(encoded):
    raw = base64.b64decode(encoded, validate=True)
    require(len(raw) == 1024, "An array must contain every one of the 128 binary64 entries")
    values = struct.unpack("<128d", raw)
    require(all(math.isfinite(value) for value in values), "Nonfinite spectral value")
    return [Fraction.from_float(value) for value in values]


def verify_record(record, seed):
    require(record["record_encoding"] == "complete-reference-record-binary64-v1", "Unknown record encoding")
    kind = record["reference"]
    require(kind in ("poisson", "wigner"), "Unknown reference family")
    require(record["seed_sha256"] == hashlib.sha256(bytes.fromhex(seed)).hexdigest(), "Seed mismatch")
    require(re.fullmatch(r"[0-9a-f]{64}", record["input_sha256"]) is not None, "Invalid matrix digest")
    values = binary64_array(record["eigenvalues_binary64_le"])
    certificate = record["certificate"]
    lower = binary64_array(certificate["lower_binary64_le"])
    upper = binary64_array(certificate["upper_binary64_le"])
    error = Fraction.from_float(certificate["eigenvalue_error_bound"])
    require(error >= 0 and lower[0] > 0, "Invalid positive-spectrum inclusion")
    require(all(lo <= value - error and value + error <= hi
                for value, lo, hi in zip(values, lower, upper)), "A complete eigenvalue enclosure fails")
    require(all(upper[index] < lower[index + 1] for index in range(127)), "Overlapping ordered intervals")
    gap_lower = [lower[index + 1] - upper[index] for index in range(127)]
    gap_upper = [upper[index + 1] - lower[index] for index in range(127)]
    lower_mean = sum((min(gap_lower[index:index + 2]) / max(gap_upper[index:index + 2])
                      for index in range(126)), Fraction(0)) / 126
    upper_mean = sum((min(Fraction(1), min(gap_upper[index:index + 2]) / max(gap_lower[index:index + 2]))
                      for index in range(126)), Fraction(0)) / 126
    statistic = record["statistic"]
    given_lower = Fraction.from_float(statistic["mean_lower"])
    given_upper = Fraction.from_float(statistic["mean_upper"])
    require(given_lower <= lower_mean <= upper_mean <= given_upper, "Ratio propagation containment fails")
    require(given_upper - given_lower < Fraction(1, 1000000), "Excessive statistic interval width")
    require(statistic["ratio_count"] == 126, "An adjacent-gap pair was omitted")
    threshold = Fraction(23, 50)
    decision = "random" if given_lower > threshold else "structured" if given_upper < threshold else "undecidable"
    require(statistic["decision"] == decision, "The registered threshold decision differs")
    metadata = record["input_metadata"]
    if kind == "poisson":
        level_bytes = base64.b64decode(metadata["original_level_integers_u40_le"], validate=True)
        sign_bytes = base64.b64decode(metadata["householder_sign_bits_le"], validate=True)
        require(len(level_bytes) == 640 and len(sign_bytes) == 64, "Incomplete structured input metadata")
        levels = [int.from_bytes(level_bytes[offset:offset + 5], "little") for offset in range(0, 640, 5)]
        require(all(levels[index] < levels[index + 1] for index in range(127)), "Incomplete distinct ideal levels")
        require(metadata["grid_power"] == 40 and metadata["duplicate_level_redraws"] >= 0,
                "The structured input grid changed")
        # This also decodes all 512 signs; every bit has one prescribed meaning.
        signs = int.from_bytes(sign_bytes, "little")
        decoded_signs = [[1 if (signs >> (128 * row + column)) & 1 else -1
                          for column in range(128)] for row in range(4)]
        require(sum(len(row) for row in decoded_signs) == 512, "Missing Householder input")
        displacement = Fraction.from_float(metadata["ideal_level_displacement_bound"])
        require(displacement >= 0, "Invalid full input displacement bound")
        require(all(abs(value - (1 + Fraction(level, 2 ** 40))) <= error + displacement
                    for value, level in zip(values, levels)), "An ideal structured level was not checked")
    else:
        require(metadata == {"grid_power": 20, "positive_shift": 129}, "The random input grid changed")
    expected = "random" if kind == "wigner" else "structured"
    return decision != expected


def independent_tail_numerator(trials, errors, probability_denominator):
    require(0 <= errors <= trials, "Invalid binomial count")
    # Horner evaluation with independent binomial coefficients, followed by
    # one power, does not share the production term-by-term recurrence.
    complement = probability_denominator - 1
    polynomial = 1
    for count in range(1, errors + 1):
        polynomial = polynomial * complement + math.comb(trials, count)
    return polynomial * complement ** (trials - errors)


def verify_complete(output, result, plan, seeds):
    output = Path(output)
    require(plan["independent_trials"] == {"wigner": 512, "poisson": 32768}, "Sample size changed")
    require(result["independent_trials"] == plan["independent_trials"], "Result denominators changed")
    counts = {"wigner": 0, "poisson": 0}
    errors = {"wigner": [], "poisson": []}
    total_records = 0
    seen = []
    for chunk in result["record_chunks"]:
        relative = PurePosixPath(chunk["path"])
        require(not relative.is_absolute() and ".." not in relative.parts
                and relative.parts[0] == "records" and str(relative) == chunk["path"], "Unsafe record path")
        path = output / str(relative)
        require(path.is_file() and not path.is_symlink(), "Missing regular record chunk")
        raw = path.read_bytes()
        require(len(raw) == chunk["bytes"] and hashlib.sha256(raw).hexdigest() == chunk["sha256"],
                "A complete chunk differs from its recorded hash")
        kind = chunk["reference"]
        require(kind in counts and chunk["first_index"] == counts[kind], "Missing or reordered chunk")
        require(chunk["records"] == 256 and chunk["last_index"] == chunk["first_index"] + 255,
                "A registered chunk must contain all 256 records")
        expected_kind = "wigner" if total_records < 512 else "poisson"
        require(kind == expected_kind, "Reference sequences were interleaved or reordered")
        count, byte_count = 0, 0
        uncompressed_hash = hashlib.sha256()
        with gzip.open(path, "rb") as source:
            for line in source:
                require(line.endswith(b"\n") and len(line) <= 7680, "A record is truncated or too large")
                uncompressed_hash.update(line)
                byte_count += len(line)
                row = json.loads(line, object_pairs_hook=unique_object)
                require(row["reference"] == kind and row["index"] == counts[kind], "Missing or duplicated trial")
                require(counts[kind] < plan["independent_trials"][kind], "Unexpected additional trial")
                if verify_record(row, seeds[kind][counts[kind]]):
                    errors[kind].append(counts[kind])
                counts[kind] += 1
                count += 1
                total_records += 1
        require(count == chunk["records"] and byte_count == chunk["uncompressed_bytes"]
                and uncompressed_hash.hexdigest() == chunk["uncompressed_sha256"], "Incomplete lossless chunk")
        seen.append(chunk["path"])
    require(counts == plan["independent_trials"] and total_records == 33280, "Incomplete trial denominators")
    actual = sorted(path.relative_to(output).as_posix() for path in (output / "records").rglob("*") if path.is_file())
    require(actual == sorted(seen), "Unknown or missing record payload")
    passed = []
    exact_tests = {}
    for key, kind, denominator, cutoff in (
            ("false_positives", "poisson", 100, 292),
            ("missed_random_references", "wigner", 10, 37)):
        count = len(errors[kind])
        trials = counts[kind]
        numerator = independent_tail_numerator(trials, count, denominator)
        total = denominator ** trials
        accepted = 40 * numerator <= total
        require(accepted == (count <= cutoff), "The registered cutoff and exact test disagree")
        saved = result["exact_binomial_tests"][key]
        require(saved == {
            "trials": trials, "errors": count, "boundary_error_probability": [1, denominator],
            "one_sided_alpha": [1, 40], "tail_numerator": str(numerator),
            "tail_denominator": str(total), "passes": accepted,
        }, "The independent exact binomial result differs")
        allowed = 2 ** 256 - 256
        correction = trials * 256
        domain_passes = 40 * (numerator * allowed + correction * total) <= total * allowed
        require(domain_passes == accepted, "The disjoint seed domain changed the fixed acceptance cutoff")
        require(result["full_seed_domain_checks"][key] == {
            "excluded_seed_count": 256, "allowed_seed_count": str(allowed),
            "lower_tail_coupling_correction": [str(correction), str(allowed)],
            "passes_with_domain_correction": domain_passes,
        }, "The full original seed-domain correction is incorrect")
        exact_tests[key] = {"trials": trials, "errors": count, "passes": accepted,
                            "numerator_sha256": hashlib.sha256(str(numerator).encode()).hexdigest(),
                            "denominator_sha256": hashlib.sha256(str(total).encode()).hexdigest()}
        passed.append(accepted)
    require(result["calibration_passed"] == all(passed), "Incorrect complete-calibration label")
    require(result["error_indices"] == errors, "An unsuccessful trial was omitted")
    return {
        "schema": "independent-complete-calibration-statistics-v2",
        "spectra_checked": total_records, "eigenvalues_checked": total_records * 128,
        "gap_ratios_checked": total_records * 126, "record_chunks_checked": len(seen),
        "independent_trials": counts, "exact_binomial_tests": exact_tests,
        "error_indices": errors, "calibration_passed": all(passed),
        "all_statistics_independently_replayed": True,
        "scope": "Exact rational interval propagation, lossless decoding, every decision and both full binomial denominators; residual arithmetic is audited separately.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    result = json.loads(args.results.read_bytes(), object_pairs_hook=unique_object)
    plan = json.loads((here / "PLAN.json").read_bytes(), object_pairs_hook=unique_object)
    seeds = json.loads((here / "SEEDS.json").read_bytes(), object_pairs_hook=unique_object)
    answer = verify_complete(args.results.parent, result, plan, seeds)
    args.out.write_text(json.dumps(answer, indent=2) + "\n")
    print(json.dumps({key: answer[key] for key in ("spectra_checked", "eigenvalues_checked", "gap_ratios_checked", "calibration_passed")}))


if __name__ == "__main__":
    main()
