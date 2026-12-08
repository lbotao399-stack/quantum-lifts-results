#!/usr/bin/env python3
"""Frozen symbolic Cartan controls with separate literal diagonal arithmetic."""
from collections import Counter
import argparse
import hashlib
from itertools import product
import json
from pathlib import Path
import resource
import sys
import time

from universal_cartan import cartan, joint_image


ROOT = Path(__file__).resolve().parents[2]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def alphabet(maximum):
    return tuple(sorted((a, b, tuple(i for i, value in enumerate(theta) if value))
                        for a, b in product(range(maximum + 1), repeat=2)
                        for theta in product((0, 1), repeat=3)
                        if 1 <= a + b + sum(theta) <= maximum))


def exterior_product(left, right):
    result = Counter()
    for first, a in left.items():
        for second, b in right.items():
            if first & second:
                continue
            sign = 1
            remaining = second
            while remaining:
                bit = remaining & -remaining
                if (first >> bit.bit_length()).bit_count() % 2:
                    sign = -sign
                remaining ^= bit
            result[first | second] += sign * a * b
    return {key: value for key, value in result.items() if value}


def literal_trace(trace, rank, labels, paired):
    result = Counter()
    # Original native trace is the sum over all2N diagonal matrix entries.
    # A symbolic power sum uses only the N positive diagonal entries.
    for colour in range(rank):
        for paired_sign in ((1, -1) if paired else (1,)):
            value = {0: 1}
            for letter in trace:
                index = labels[letter]
                scalar = ((17 * index + 13 * colour + 7) % 11) - 5
                mask = (1 << (index * rank + colour)) if len(letter[2]) % 2 == 0 else 0
                value = exterior_product(value, {mask: paired_sign * scalar})
            for mask, coefficient in value.items():
                result[mask] += coefficient
    return {key: value for key, value in result.items() if value}


def literal_polynomial(row, rank, labels, paired):
    result = Counter()
    for word, coefficient in row.items():
        term = {0: coefficient}
        for trace in word:
            term = exterior_product(term, literal_trace(trace, rank, labels, paired))
        for mask, value in term.items():
            result[mask] += value
    return {key: value for key, value in result.items() if value}


def run(registration):
    registration = Path(registration)
    control = json.loads(registration.read_text())
    if control["schema"] != "universal-native-Cartan-control-registration-v1":
        raise ValueError("Wrong symbolic-control registration.")
    limit = control["resources"]
    resource.setrlimit(resource.RLIMIT_CPU, (limit["CPU_seconds"], limit["CPU_seconds"] + 1))
    resource.setrlimit(resource.RLIMIT_AS, (limit["address_space_bytes"], limit["address_space_bytes"]))
    wall, cpu = time.monotonic_ns(), time.process_time_ns()
    runtime = ROOT / "algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync"
    sys.path.insert(0, str(runtime))
    import sp_environment
    from fortuity.full import words as native_words
    letters = alphabet(2)
    linear = alphabet(1)
    labels = {letter: index for index, letter in enumerate(letters)}
    counts = Counter()
    fingerprint = hashlib.sha256()

    def q(row):
        result = Counter()
        for word, coefficient in row.items():
            for output, value in native_words.Q_multi(word).items():
                result[output] += coefficient * value
        return {word: value for word, value in result.items() if value}

    def check(word, kind):
        row = {word: 1}
        normal = cartan(row)
        if normal != cartan(sp_environment.canonical(row)):
            raise ArithmeticError(("canonicalization", word))
        if cartan(q(row)):
            raise ArithmeticError(("Cartan boundary", word))
        combined = joint_image(row, q)
        if {key[1]: value for key, value in combined.items() if key[0] == "Cartan"} != normal:
            raise ArithmeticError(("direct-sum coordinates", word))
        for rank in control["literal_diagonal_colour_ranks"]:
            direct = literal_polynomial(row, rank, labels, True)
            symbolic = literal_polynomial(normal, rank, labels, False)
            if direct != symbolic:
                raise ArithmeticError(("literal diagonal/exterior evaluation", rank, word, direct, symbolic))
            fingerprint.update(repr((word, rank, sorted(direct.items()))).encode())
            counts["literal_diagonal_checks"] += 1
        counts[kind] += 1
        counts["symbolic_nonzero"] += bool(normal)
        counts["Cartan_boundaries_exactly_zero"] += 1

    for size in control["single_trace_domain"]["lengths"]:
        for trace in product(letters, repeat=size):
            check((trace,), "single_trace_inputs")
    for first in product(linear, repeat=2):
        for second in product(linear, repeat=2):
            check((first, second), "multitrace_inputs")
    if counts["single_trace_inputs"] != control["single_trace_domain"]["all_ordered_inputs"]:
        raise ArithmeticError("Incomplete connected domain.")
    if counts["multitrace_inputs"] != control["multitrace_domain"]["all_ordered_inputs"]:
        raise ArithmeticError("Incomplete product domain.")
    files = {registration.resolve(), Path(__file__).resolve(), Path(__file__).with_name("universal_cartan.py").resolve()}
    for module in tuple(sys.modules.values()):
        source = getattr(module, "__file__", None)
        if source:
            path = Path(source).resolve()
            if path.is_relative_to(ROOT) and path.suffix == ".py":
                files.add(path)
    return {"passed": True, "registration_sha256": digest(registration), "counts": dict(counts),
            "literal_evaluation_sha256": fingerprint.hexdigest(),
            "resources": {"wall_ns": time.monotonic_ns() - wall,
                          "CPU_ns": time.process_time_ns() - cpu,
                          "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024},
            "source_files": [{"path": str(path.relative_to(ROOT)), "sha256": digest(path)} for path in sorted(files)],
            "scope": "Exact normal-form implementation controls only. No finite-rank injectivity or new cohomology/quantum result is inferred.",
            "score_claim": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registration", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.registration)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": result["passed"], "counts": result["counts"], "resources": result["resources"]}))
