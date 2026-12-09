"""Complete formal native primitive with every raising equation retained.

The input target is a literal formal polynomial, for example a fully
certified finite-colour identity.  No finite relation is discarded or
numerically substituted here.  Finite-quotient, novelty and quantum claims
remain separate obligations.  All homogeneous solutions of this complete
formal highest-primitive equation are returned.
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction
from pathlib import Path
import operator
import sys

import complete_exact_solve

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def native_definitions():
    sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
    import sp3_native
    return sp3_native


def source_basis(weight, length, native, *, maximum_source_words=100000):
    weight = tuple(operator.index(value) for value in weight)
    length = operator.index(length)
    if len(weight) != 5 or min(weight) < 0 or length < 0:
        raise ValueError("Five nonnegative native charges and nonnegative length are required.")
    maximum_source_words = operator.index(maximum_source_words)
    if maximum_source_words < 1:
        raise ValueError("The full source-word guard must be positive.")
    words, complete_contents = [], []
    stable_rank = max(3, length)
    for content in native.contents(weight, length):
        values = set()
        for word in native.multitraces_with_content(content):
            sign, canonical = native.canonical(word)
            if sign:
                values.add(canonical)
            if len(words) + len(values) > maximum_source_words:
                raise complete_exact_solve.Unresolved("The complete source-word guard was reached.")
        counts = Counter(content)
        bosons = tuple(sorted((count for letter, count in counts.items()
                               if not native.is_ferm(letter)), reverse=True))
        fermions = tuple(sorted((count for letter, count in counts.items()
                                 if native.is_ferm(letter)), reverse=True))
        expected = int(native.multiplicity_parts(bosons, fermions, stable_rank))
        if len(values) != expected:
            raise ArithmeticError({"reason": "Complete native words do not saturate the stable character",
                                   "content": content, "words": len(values), "character": expected})
        words.extend(sorted(values))
        complete_contents.append({"content": content, "stable_rank": stable_rank,
                                  "stable_character_dimension": expected,
                                  "complete_trace_words": len(values)})
    if len(set(words)) != len(words):
        raise AssertionError("Distinct exact letter contents overlapped.")
    return words, complete_contents


def joint_column(word, native):
    result = {(0, target): coefficient for target, coefficient in native.differential(word)}
    for direction in (1, 2, 3):
        result.update({(direction, target): coefficient
                       for target, coefficient in native.raising(word, direction).items()})
    return result


def validate_target(target, weight, length, native):
    target = complete_exact_solve.clean(target)
    for word in target:
        sign, canonical = native.canonical(word)
        if sign != 1 or canonical != word:
            raise ValueError("Every target word must be in the unchanged full native canonical form.")
        letters = [letter for trace in word for letter in trace]
        actual = (sum(letter[0] for letter in letters), sum(letter[1] for letter in letters)) + tuple(
            sum(index in letter[2] for letter in letters) for index in range(3))
        if actual != tuple(weight) or len(letters) != length + 1:
            raise ValueError("The literal target lies outside the complete declared native degree.")
    return target


def solve(target, weight, length, *, native=None, maximum_source_words=100000,
          maximum_joint_entries=10000000, **guards):
    native = native or native_definitions()
    weight = tuple(operator.index(value) for value in weight)
    length = operator.index(length)
    target = validate_target(target, weight, length, native)
    words, contents = source_basis(weight, length, native,
                                   maximum_source_words=maximum_source_words)
    columns, entries = [], 0
    for word in words:
        column = joint_column(word, native)
        entries += len(column)
        if entries > maximum_joint_entries:
            raise complete_exact_solve.Unresolved("The complete joint-map entry guard was reached.")
        columns.append(column)
    joint_target = {(0, word): value for word, value in target.items()}
    answer = complete_exact_solve.solve(columns, joint_target, **guards)
    homogeneous = [{words[index]: value for index, value in direction.items()}
                   for direction in answer["homogeneous_coefficients"]]
    answer.update(
        schema="complete-formal-native-highest-primitive-v1",
        weight=weight, source_length=length,
        source_words=words, complete_content_characters=contents,
        joint_map_nonzero_entries=entries,
        homogeneous_native_polynomials=homogeneous,
        literal_target=target,
        source_space="Every formal native symplectic trace word, with cyclic/reversal signs only",
        equation_space="Full literal Q0 and all three full raising maps, tagged separately",
        finite_colour_quotient_claim=False, quantum_lift_claim=False,
        new_discovery_claim=False, score_claim=0,
    )
    if answer["status"] == "solved":
        answer["particular_native_polynomial"] = {
            words[index]: value for index, value in answer["particular_coefficients"].items()}
    # Preserve coefficients exactly; no common-factor normalization is applied.
    for polynomial in homogeneous:
        if native.q(polynomial):
            raise AssertionError("A complete homogeneous native differential is nonzero.")
        for direction in (1, 2, 3):
            image = Counter()
            for word, coefficient in polynomial.items():
                for changed, value in native.raising(word, direction).items():
                    image[changed] += coefficient * value
            if any(image.values()):
                raise AssertionError("A complete homogeneous native raising equation is nonzero.")
    return answer
