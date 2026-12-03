"""Explicit auxiliary-to-native Taylor substitution, with pinned Q0 signs.

This is coefficient substitution, not a colour or Taylor projector.
The eight exterior bookkeeping parameters are retained exactly.  All
native letters use the pinned (a,b,S) coefficient convention without any
rescaling.  The old auxiliary Z is mapped with its existing minus sign.
"""

from collections import Counter
from functools import cache
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, permutations
from math import factorial
from pathlib import Path
import argparse
import json

from native_jets import LETTERS, clean, exterior_product, q0, q0_letter, raising

HERE = Path(__file__).resolve().parent
COMMIT = "c778cd7c3ceb72ad8082d791b2aee5f0df082164"
LETTER_PATH = HERE / "inputs" / COMMIT / "algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/vendor/fortuity/full/letters.py"


def load_native():
    manifest = json.loads((HERE.parent / "f4_complete_source_20261124/survival_input_manifest.json").read_text())
    records = manifest if isinstance(manifest, list) else manifest.get("files", manifest.get("inputs"))
    if records is None:
        raise ValueError("unrecognized public manifest")
    relative = str(LETTER_PATH.relative_to(HERE / "inputs" / COMMIT))
    record = next(record for record in records if record["path"] == relative and record["commit"] == COMMIT)
    actual = sha256(LETTER_PATH.read_bytes()).hexdigest()
    if actual != record["sha256"]:
        raise ValueError("native Taylor input digest mismatch")
    spec = spec_from_file_location("f4_pinned_native_letters", LETTER_PATH)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module, actual


NATIVE, NATIVE_SHA256 = load_native()


def exterior_multiply(left, right):
    answer = Counter()
    for a, x in left.items():
        for b, y in right.items():
            mask, phase = exterior_product(a, b)
            if phase:
                answer[mask] += x * y * phase
    return {mask: value for mask, value in answer.items() if value}


def native_letters(degree):
    return tuple((a, b, flavours) for a in range(degree + 1)
                 for b in range(degree - a + 1)
                 for flavours in combinations(range(3), degree - a - b))


@cache
def letter_map(letter):
    """Read the auxiliary coefficient after z+=sum xi_i eta_i+, etc.

    Exterior order is xi_0,...,xi_3,eta_0+,...,eta_3-.  Each z term
    is xi_i eta_i; this fixes all signs, rather than invoking a convention.
    The Taylor coefficient is exactly the existing coefficient, not a
    derivative rescaled by a factorial.
    """
    degree = len(letter)
    requested = sum(1 << i for i in letter)
    dotted = [{(1 << i) | (1 << (4 + 2 * i + spin)): 1 for i in range(4)}
              for spin in range(2)]
    answer = Counter()
    for native in native_letters(degree):
        a, b, flavours = native
        expanded = {0: 1}
        for spin, count in enumerate((a, b)):
            for _ in range(count):
                expanded = exterior_multiply(expanded, dotted[spin])
        for flavour in flavours:
            expanded = exterior_multiply(expanded, {1 << flavour: 1})
        for mask, coefficient in expanded.items():
            if mask & 15 == requested:
                answer[(mask >> 4, (native,))] += coefficient * (-1 if degree == 3 else 1)
    return {key: value for key, value in answer.items() if value}


def product(left, right):
    answer = Counter()
    for (a, word), x in left.items():
        for (b, tail), y in right.items():
            mask, phase = exterior_product(a, b)
            if phase:
                phase *= (-1) ** (sum(NATIVE.is_ferm(letter) for letter in word) * b.bit_count())
                answer[(mask, word + tail)] += phase * x * y
    return {key: value for key, value in answer.items() if value}


def map_word(word):
    answer = {(0, ()): 1}
    for letter in word:
        answer = product(answer, letter_map(tuple(letter)))
    return answer


def map_expression(expression):
    answer = Counter()
    for word, coefficient in expression.items():
        for key, value in map_word(word).items():
            answer[key] += coefficient * value
    return {key: value for key, value in answer.items() if value}


def native_q0(expression):
    answer = Counter()
    for (mask, word), coefficient in expression.items():
        preceding = mask.bit_count()
        for position, letter in enumerate(word):
            for value, left, right in NATIVE.Q_letter(letter):
                answer[(mask, word[:position] + (left, right) + word[position + 1:])] += coefficient * value * (-1) ** preceding
            preceding += NATIVE.is_ferm(letter)
    return {key: value for key, value in answer.items() if value}


def permutation_sign(order):
    return (-1) ** sum(a > b for i, a in enumerate(order) for b in order[i + 1:])


def highest_tensor_coefficient():
    """Coefficient of the native highest tensor, without enumerating zero terms.

    Auxiliary Young rows are (0123),(0123),(012),(012).  Column
    antisymmetrization contributes4!^3*2!, because identical odd indices
    cancel its permutation signs.  Only the first two rows may permute to
    the target (++++)(----)(012)(012).  All omitted row permutations have
    a wrong scalar in a fixed target slot, hence coefficient zero.
    """
    column_stabilizer = factorial(4) ** 3 * factorial(2)
    total = 0
    terms = []
    for first in permutations(range(4)):
        for second in permutations(range(4)):
            # The first8 physical letters are odd gauginos.  Moving the
            #8 marker coefficients to the left contributes(-1)^28=1.
            marker_order = tuple(2 * i for i in first) + tuple(2 * i + 1 for i in second)
            value = column_stabilizer * permutation_sign(first) * permutation_sign(second) * permutation_sign(marker_order)
            total += value
            terms.append(value)
    native_coefficient = factorial(2) ** 3 * factorial(4) ** 2
    if total % native_coefficient:
        raise ArithmeticError("nonintegral native highest-tensor multiple")
    return {"auxiliary_column_stabilizer": column_stabilizer,
            "retained_row_permutations": len(terms),
            "minimum_contribution": min(terms), "maximum_contribution": max(terms),
            "substituted_highest_tensor_coefficient": total,
            "native_highest_tensor_coefficient": native_coefficient,
            "unnormalized_intertwiner_multiple": total // native_coefficient,
            "normalization": "No division by this multiple is applied to native cochains or Q0."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "polarization-verification.json")
    args = parser.parse_args()
    q0_checks = []
    for letter in LETTERS:
        source = {(letter,): 1}
        if q0(q0(source)):
            raise ArithmeticError(("auxiliary nilpotence", letter))
        left = map_expression(q0(source))
        right = native_q0(map_expression(source))
        if left != right:
            raise ArithmeticError(("Taylor intertwining", letter, left, right))
        q0_checks.append({"letter": letter, "native_terms": len(letter_map(letter)),
                          "action_terms": len(right), "passed": True})
        for lower in range(3):
            if q0(raising(source, lower)) != raising(q0(source), lower):
                raise ArithmeticError(("raising covariance", letter, lower))
    all_native = tuple(letter for degree in (1, 2, 3) for letter in native_letters(degree))
    for letter in all_native:
        if native_q0(native_q0({(0, (letter,)): 1})):
            raise ArithmeticError(("pinned native nilpotence", letter))
    coefficient = highest_tensor_coefficient()
    if coefficient["unnormalized_intertwiner_multiple"] != 3456:
        raise ArithmeticError(coefficient)
    result = {"schema": "f4-literal-taylor-intertwiner-v1", "passed": True,
              "auxiliary_letters_checked": len(LETTERS), "letter_checks": q0_checks,
              "native_letters_nilpotence_checked": len(all_native),
              "raising_commutators_checked": 3 * len(LETTERS),
              "highest_tensor": coefficient, "pinned_native_letters_sha256": NATIVE_SHA256,
              "source_sha256": {name: sha256((HERE / name).read_bytes()).hexdigest()
                                for name in ("polarization.py", "native_jets.py")},
              "scope": "Exact Taylor conversion and word action only. Complete invariant bases and complete action matrices remain unconstructed; no C04 credit."}
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({key: value for key, value in result.items() if key != "letter_checks"}), flush=True)


if __name__ == "__main__":
    main()
