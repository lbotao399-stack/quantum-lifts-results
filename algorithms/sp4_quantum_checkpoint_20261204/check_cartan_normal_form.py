#!/usr/bin/env python3
"""Compare the exact normal form with the frozen literal Cartan evaluator."""
import os
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'
from collections import Counter
import hashlib
from itertools import product
import json
from pathlib import Path
import random
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / 'sp4_incoming_20261204'
sys.path.insert(0, str(OLD))
import verify_augmented_rank as literal
from cartan_normal_form import polynomial_normal_form, word_normal_form


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    started = time.process_time_ns()
    source_path = HERE / 'extended-rank.json'
    source = json.loads(source_path.read_text())
    assignments = source['cartan_assignments']
    assert len(assignments) == 16
    evaluators = [literal.Cartan(assignments[start:start + 4]) for start in range(0, 16, 4)]
    letters = tuple((0, 0, subset) for subset in literal.base.SUBSETS)

    def values(word):
        return tuple(value for evaluator in evaluators for value in evaluator.word(word))

    def compare(word):
        sign, normalized = word_normal_form(word)
        actual = values(word)
        expected = tuple(sign * value % literal.P for value in values(normalized)) if sign else (0,) * 16
        assert actual == expected, word

    trace_count = 0
    for length in (2, 3, 4):
        for trace in product(letters, repeat=length):
            compare((trace,))
            trace_count += 1
    double_count = 0
    for first in product(letters, repeat=2):
        for second in product(letters, repeat=2):
            compare((first, second))
            double_count += 1
    scalar, odd_first, odd_second = (0, 0, (0,)), (0, 0, (0, 1)), (0, 0, (0, 2))
    first, second = (scalar, odd_first), (scalar, odd_second)
    assert any(values((first, second)))
    assert values((first, second)) == tuple(-x % literal.P for x in values((second, first)))
    assert word_normal_form((first, first))[0] == 0
    assert word_normal_form(((scalar, odd_first, scalar, odd_first),))[0] == 0
    rng = random.Random(202612046788)
    aggregate_count = 37
    for _ in range(aggregate_count):
        polynomial = Counter()
        for _ in range(24):
            word = tuple(tuple(rng.choice(letters) for _ in range(2)) for _ in range(2))
            polynomial[word] += rng.randrange(-100, 101)
        normalized = polynomial_normal_form(polynomial, literal.P)
        for evaluator in evaluators:
            assert evaluator.polynomial(polynomial) == evaluator.polynomial(normalized)
    result = {'schema': 'Cartan-only-graded-normal-form-controls-v1', 'passed': True,
              'normal_form_sha256': sha(HERE / 'cartan_normal_form.py'),
              'proof_sha256': sha(HERE / 'CARTAN_NORMAL_FORM_PROOF.md'),
              'verifier_sha256': sha(__file__),
              'literal_reference_sha256': sha(OLD / 'verify_augmented_rank.py'),
              'assignment_source_sha256': sha(source_path),
              'Cartan_points': 16, 'signed_colours_per_point': 12,
              'complete_single_trace_words': trace_count,
              'complete_two_trace_words': double_count,
              'individual_word_values_checked': 16 * (trace_count + double_count),
              'complete_coefficient_aggregation_checks': aggregate_count,
              'aggregate_values_checked': aggregate_count * 16,
              'nonzero_odd_trace_exchange_control': True,
              'repeated_odd_letter_and_trace_controls': True,
              'cpu_ns': time.process_time_ns() - started,
              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'scope': 'Implementation controls against unchanged literal twelve-colour dictionary multiplication. The exact algebraic proof, not sampled zeros, establishes the universal normal-form identity.'}
    (HERE / 'cartan-normal-form-controls.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in ['passed', 'individual_word_values_checked', 'aggregate_values_checked', 'cpu_ns', 'peak_rss_kib']}))


if __name__ == '__main__':
    resource.setrlimit(resource.RLIMIT_CPU, (120, 130))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    main()
