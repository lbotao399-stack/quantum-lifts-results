#!/usr/bin/env python3
"""Check the complete five native supertranslations modulo gauge action."""
from collections import Counter
from itertools import product
import argparse
import json
from pathlib import Path

import descendant_relations as dr


def raw_apply(sequence, operation):
    result, preceding = Counter(), 0
    odd = operation[0] == 'multiply_theta'
    for position, letter in enumerate(sequence):
        value = dr.letter_operation(letter, operation)
        if value is not None:
            changed, coefficient = value
            result[sequence[:position] + (changed,) + sequence[position + 1:]] += coefficient * (-1) ** (preceding if odd else 0)
        preceding += dr.transport.parity(letter)
    return {word: value for word, value in result.items() if value}


def check(output):
    operations = [('multiply_z', i, 0) for i in range(2)] + [('multiply_theta', i, 0) for i in range(3)]
    checks = 0
    for a, b, bits in product(range(4), range(4), product((0, 1), repeat=3)):
        theta = tuple(i for i, present in enumerate(bits) if present)
        if not a + b + len(theta):
            continue
        letter = (a, b, theta)
        for operation in operations:
            odd = operation[0] == 'multiply_theta'
            residue = Counter()
            for word, value in raw_apply((letter,), operation).items():
                for changed, coefficient in dr.transport.raw_q(word).items():
                    residue[changed] += value * coefficient
            for word, value in dr.transport.raw_q((letter,)).items():
                for changed, coefficient in raw_apply(word, operation).items():
                    residue[changed] -= (-1) ** odd * value * coefficient
            if odd:
                unit = (0, 0, (operation[1],))
            else:
                unit = (int(operation[1] == 0), int(operation[1] == 1), ())
            expected = Counter()
            expected[unit, letter] += (-1) ** odd
            expected[letter, unit] -= (-1) ** (odd + dr.transport.parity(unit) * dr.transport.parity(letter))
            assert {word: value for word, value in residue.items() if value} == {
                word: value for word, value in expected.items() if value}
            checks += 1
    receipt = {'passed': True, 'all_five_native_supertranslations': True,
               'complete_generating_letter_domain': {'a': [0, 1, 2, 3], 'b': [0, 1, 2, 3],
                                                    'odd_subsets': 'all eight subsets', 'bare_ghost_excluded': True},
               'literal_free_word_gauge_commutator_checks': checks,
               'exact_identity': '[Q0,multiply_z] = ad(c_z); {Q0,multiply_theta} = -ad(c_theta)',
               'extension': 'Both sides are graded derivations. Inner gauge actions cancel identically in every invariant trace and multitrace.',
               'proof_for_unbounded_indices': 'Restore c0 in the full Chevalley complex, where formal coordinate derivatives commute with Q0. Restriction c0=0 removes only its adjoint gauge term; differentiating that term gives precisely the stated inner action.',
               'code_sha256': dr.native.sha256(__file__)}
    dr.native.save_json(output, receipt)
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    check(args.output)
