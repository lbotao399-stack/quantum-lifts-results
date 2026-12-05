"""Evaluate a production right-hand side as an exact rational vector in the same traceless lift."""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from action import PRIME, canonical_profile, npy_digest, setup


def run(package, reference, order, target):
    plans, frame, _ = setup(package, order, target)
    from sp_full_profiles import profile
    description = plans[0]["targets"][target]
    expected_profile = canonical_profile(description["profile"])
    raw = (package/"quantum_source"/f"Q{order}.json.gz").read_bytes()
    manifest = json.loads((package/"quantum_source/result.json").read_bytes())
    if sha256(raw).hexdigest() != manifest["files"][f"Q{order}.json.gz"]:
        raise ArithmeticError("The original direct quantum image changed")
    terms = {}
    for coefficient, multitrace in json.loads(gzip.decompress(raw))["terms"]:
        word = tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace) for trace in multitrace)
        if profile(tuple(letter for trace in word for letter in trace)) == expected_profile:
            if word in terms:
                raise ValueError("A native right-hand-side term was repeated")
            terms[word] = -Fraction(coefficient)
    denominator, numerators = frame.evaluate(terms)
    inv = pow(denominator, -1, PRIME)
    residues = np.array([n%PRIME*inv%PRIME for n in numerators], dtype="<u4")
    record = next(t for t in json.loads(reference.read_bytes())["targets"]
                  if (t["equation"], t["target"]) == (order, target))
    if npy_digest(residues) != record["rhs_sha256"]:
        raise ArithmeticError("The rational right-hand side differs from production")
    return {"order": order, "target": target, "dimension": description["dimension"], "width": frame.width,
            "source_terms": len(terms), "denominator": denominator, "numerators": numerators,
            "production_npy_sha256": record["rhs_sha256"]}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--package", type=Path, required=True)
    p.add_argument("--reference", type=Path, required=True)
    p.add_argument("--order", type=int, choices=(1,2), required=True)
    p.add_argument("--target", type=int, required=True)
    p.add_argument("--write", type=Path, required=True)
    a = p.parse_args()
    result = run(a.package.resolve(), a.reference, a.order, a.target)
    encoded = json.dumps(result, separators=(",", ":")).encode()
    a.write.write_bytes(gzip.compress(encoded, mtime=0))
    print(result["source_terms"], result["width"], result["denominator"],
          sum(x != 0 for x in result["numerators"]), flush=True)
