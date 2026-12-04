#!/usr/bin/env python3
"""Compare all coefficients of the two independently reconstructed packets."""
import gzip
import hashlib
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SUBSETS = tuple(sorted(s for n in (1, 2, 3) for s in combinations(range(3), n)))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def packed(rows):
    return {tuple(tuple((0, 0, SUBSETS[code]) for code in bytes.fromhex(trace)) for trace in traces): int(coefficient)
            for coefficient, traces in rows}


def tuples(rows):
    return {tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace) for trace in traces): int(coefficient)
            for coefficient, traces in rows}


def main():
    source = HERE.parent / "new-boundary-exact.json.gz"
    independent = HERE / "new-boundary-independent-exact.json.gz"
    certificate = json.loads((HERE.parent / "boundary-rank116.json").read_text())
    review = json.loads((HERE / "boundary-rank116-review.json").read_text())
    assert sha(source) == certificate["fresh_exact_polynomials_sha256"]
    assert sha(independent) == review["new_exact_packet_sha256"]
    left, right = load(source), load(independent)
    counts = {}
    for name in ("source", "image"):
        a, b = packed(left[name]), tuples(right[name])
        assert len(a) == len(left[name]) and len(b) == len(right[name])
        assert a == b
        counts[name] = len(a)
    assert left["modular_scale"] == right["integer_modular_scale"]
    result = {"passed": True, "source_sha256": sha(source), "independent_sha256": sha(independent),
              "verifier_sha256": sha(Path(__file__)), "exact_coefficient_counts": counts,
              "complete_integer_coefficient_equality": True, "shared_polynomial_hash_only": False}
    (HERE / "integer-packet-comparison.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
