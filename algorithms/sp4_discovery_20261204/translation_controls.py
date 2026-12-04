#!/usr/bin/env python3
"""Check the relative supertranslation action needed by the primitive audit.

Unlike linear coordinate changes, translations commute with Q0 only modulo
an inner colour action.  This exact tensor check keeps that term and proves
its vanishing after every trace, so a Pieri argument applies to cohomology.
No candidate, cohomology rank, or primitive answer is supplied here.
"""
from collections import Counter
from itertools import product
import argparse
from pathlib import Path

from casimir_omega import coordinate_odd, unit_raw
from super_transport import parity, raw_q
from descendant_relations import native


def clean(row):
    return {word: value for word, value in row.items() if value}


def append(result, row, coefficient=1):
    for word, value in row.items():
        result[word] += coefficient * value


def translation_letter(letter, direction):
    a, b, theta = letter
    if direction == 0:
        return (a + 1, b, theta), a + 1
    if direction == 1:
        return (a, b + 1, theta), b + 1
    index = direction - 2
    if index in theta:
        return None
    factor = (-1) ** (len(theta) + sum(value < index for value in theta))
    return (a, b, tuple(sorted(theta + (index,)))), factor


def translation_raw(sequence, direction):
    result, before = Counter(), 0
    for index, letter in enumerate(sequence):
        term = translation_letter(letter, direction)
        if term:
            changed, coefficient = term
            result[sequence[:index] + (changed,) + sequence[index + 1:]] += (
                coefficient * (-1) ** (coordinate_odd(direction) * before))
        before += parity(letter)
    return clean(result)


def run(output):
    # Include all letters in the registered sector and every one-step image.
    letters = [(a, b, tuple(i for i, bit in enumerate(bits) if bit))
               for a, b, bits in product(range(5), range(5), product((0, 1), repeat=3))
               if a + b + sum(bits)]
    inner_checks = covariance_checks = 0
    for letter in letters:
        for direction in range(5):
            result = Counter()
            for sequence, coefficient in translation_raw((letter,), direction).items():
                append(result, raw_q(sequence), coefficient)
            for sequence, coefficient in raw_q((letter,)).items():
                append(result, translation_raw(sequence, direction),
                       -(-1) ** coordinate_odd(direction) * coefficient)
            first_jet = ((1, 0, ()) if direction == 0 else (0, 1, ()) if direction == 1
                         else (0, 0, (direction - 2,)))
            coefficient = (-1) ** coordinate_odd(direction)
            expected = Counter({(first_jet, letter): coefficient})
            expected[letter, first_jet] -= coefficient * (-1) ** (parity(first_jet) * parity(letter))
            assert clean(result) == clean(expected), (letter, direction, clean(result), clean(expected))
            inner_checks += 1
        for i, j, direction in product(range(5), repeat=3):
            result = Counter()
            for sequence, coefficient in translation_raw((letter,), direction).items():
                append(result, unit_raw(sequence, i, j), coefficient)
            sign = (-1) ** ((coordinate_odd(i) + coordinate_odd(j)) * coordinate_odd(direction))
            for sequence, coefficient in unit_raw((letter,), i, j).items():
                append(result, translation_raw(sequence, direction), -sign * coefficient)
            if j == direction:
                append(result, translation_raw((letter,), i), -1)
            assert not clean(result), (letter, i, j, direction, clean(result))
            covariance_checks += 1
    receipt = {
        'passed': True, 'all_positive_jet_letters_checked': len(letters),
        'Q0_translation_inner_derivation_checks': inner_checks,
        'GL_supertranslation_covariance_checks': covariance_checks,
        'bosonic_Q_commutator': '[Q0,D_z] = ad(C_z)',
        'fermionic_Q_anticommutator': '{Q0,D_theta} = -ad(C_theta)',
        'relative_complex_conclusion': 'The graded cyclic colour trace of an inner graded commutator is zero. The derivation extension annihilates every gauge-invariant trace and multitrace, so these translations induce cohomology maps.',
        'covariance_conclusion': '[E_ij,D_k]_super = delta_jk D_i; the full descendant image is a GL(2|3)-equivariant image of V tensor H at coordinate degree one lower.',
        'no_primitive_or_cohomology_rank_claim': True,
        'source_sha256': native.sha256(__file__),
    }
    native.save_json(output, receipt)
    print(receipt, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    assert __debug__
    run(args.out)
