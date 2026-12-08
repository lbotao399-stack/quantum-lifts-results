"""Compute the three classical Ward values of the complete R-007 source components."""
import argparse
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
import json
from math import comb, lcm
from pathlib import Path
import sys

import numpy as np

from action import ExactFrame, PRIME
from check_integer_rhs import terms_by_target
from shared_targets import read


def integral_derivative(terms, source_degree, frame):
    """Differentiate the cyclic traces before their signed exterior products."""
    from fortuity.full.letters import is_ferm
    from fortuity.full.words import Q_word
    from fortuity.hwcoh.evalg import table

    k = frame.k
    change = k - source_degree
    values = ExactFrame(frame, table)

    @lru_cache(None)
    def degree(trace):
        return sum(is_ferm(l) for l in trace)

    @lru_cache(None)
    def original(trace):
        return values.trace(trace) if degree(trace) <= k else None

    @lru_cache(None)
    def derivative(trace):
        wanted = degree(trace) + change
        if not 0 <= wanted <= k:
            return None
        total = np.zeros((1, comb(k, wanted)), dtype=object)
        for coeff, transformed in Q_word(trace):
            if degree(transformed) == wanted:
                _, entry = values.trace(transformed)
                total += coeff * entry
        return (wanted, total) if total.any() else None

    unit = (0, np.ones((1,1), dtype=object))

    def product(left, right):
        if left is None or right is None or left[0] + right[0] > k:
            return None
        return values.multiply(left, right, np.multiply, 0)

    denominator = lcm(*(c.denominator for c in terms.values()))
    numerator = 0
    for word, weight in terms.items():
        if sum(map(degree, word)) != source_degree:
            raise ValueError("Mixed exterior degrees in an original target profile")
        ordinary, changed, parity = unit, None, 0
        for trace in word:
            previous = product(changed, original(trace))
            current = product(ordinary, derivative(trace))
            if current is not None:
                d, entry = current
                sign = -1 if parity else 1
                changed = (d, sign * entry if previous is None else previous[1] + sign * entry)
            else:
                changed = previous
            ordinary = product(ordinary, original(trace))
            parity ^= degree(trace) % 2
        if changed is not None:
            numerator += int(weight * denominator) * int(changed[1].item())
    return Fraction(numerator, denominator)


def modular_derivative(terms, frame):
    """Use the separate native matrix product rule on the undifferentiated source."""
    from native_su_derivation_v1 import word_images
    words = list(terms)
    total = 0
    for start in range(0, len(words), 512):
        batch = words[start:start+512]
        coefficients = np.asarray([terms[w].numerator * pow(terms[w].denominator, -1, PRIME) % PRIME
                                   for w in batch], dtype=np.int64)
        total = (total + int(coefficients @ word_images(batch, frame)[:,0])) % PRIME
    return total


def verify(repository):
    package = repository / "algorithms/su3_independent_prime_20261118"
    runtime = package / "runtime/work/sp3-native.nosync"
    sys.path.insert(0, str(runtime))
    import sp_environment
    from fortuity.full.evalg import Frame
    from fortuity.full.letters import letters_up_to

    letters = sorted(l for l in letters_up_to(2,2) if sum(l[:2]) <= 2)
    integer = Frame(3, 1, 5, [5], letters, seed=151, p=PRIME)
    modular = Frame(3, 1, 5, [5], letters, seed=151, p=PRIME)
    rng = np.random.default_rng(7321)
    digest = sha256()
    for l in letters:
        values = rng.integers(-2, 3, size=integer.L[l][1].shape)
        values[...,2,2] = -values[...,0,0] - values[...,1,1]
        integer.L[l][1][:] = values
        modular.L[l][1][:] = values % PRIME
        digest.update(values.astype("<i8").tobytes())
    records = []
    for order, name in ((1, "su3_correction_profiles_v1.json"), (2, "su3_second_correction_profiles_v1.json")):
        plan = read(runtime / name)
        polynomials = terms_by_target(package, order, plan)
        expected = {9,12} if order == 1 else {31}
        if set(polynomials) != expected:
            raise ValueError("Unexpected support of the pinned direct quantum source")
        for target, terms in sorted(polynomials.items()):
            exact = integral_derivative(terms, plan["targets"][target]["fermions"], integer)
            reduced = modular_derivative(terms, modular)
            if not exact or exact.numerator * pow(exact.denominator, -1, PRIME) % PRIME != reduced:
                raise ArithmeticError("The independent classical derivative failed")
            records.append({"order":order, "target":target, "negative_source_terms":len(terms),
                            "top_exterior_coefficient":str(exact), "native_mod_1000033":reduced})
    if Fraction(records[0]["top_exterior_coefficient"]) + Fraction(records[1]["top_exterior_coefficient"]):
        raise ArithmeticError("The two first-order source derivatives do not cancel")
    return {"matrix_size":3, "exterior_generators":5, "integral_frame_sha256":digest.hexdigest(),
            "evaluations":records}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--write", type=Path)
    a = p.parse_args()
    raw = json.dumps(verify(a.repository.resolve()), indent=2) + "\n"
    if a.write:
        a.write.write_text(raw)
    print(raw, end="")
