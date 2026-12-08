"""Independent exact-arithmetic checks of sparse primitive construction."""
from fractions import Fraction
from itertools import product
import hashlib
import json
from pathlib import Path
import random
import resource
import sys
import time

from flint import fmpq_mat
import exact_preimage

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'algorithms/native_solver_20261204'))
import sp3_native as native


def rank(rows, width):
    matrix = fmpq_mat([[str(row.get(i, 0)) for i in range(width)] for row in rows])
    return matrix.rref()[1]


def run():
    start, cpu = time.monotonic_ns(), time.process_time_ns()
    registration = json.loads((HERE / 'PREIMAGE_CONTROL_REGISTER.json').read_text())
    generator = random.Random(registration['matrix_controls']['seed'])
    results = []
    for case in range(registration['matrix_controls']['random_cases']):
        count, width = 1 + case % 12, 2 + case % 12
        rows = [{j: Fraction(generator.randint(-7, 7), generator.randint(1, 5))
                 for j in range(width - 1)} for _ in range(count)]
        if case % 3 == 0 and count > 1:
            rows[-1] = rows[0]
        target = {}
        if case % 2:
            target = {width - 1: Fraction(1)}
        else:
            factors = [Fraction(generator.randint(-5, 5), generator.randint(1, 4))
                       for _ in rows]
            target = {j: sum((factor * row.get(j, 0) for factor, row in zip(factors, rows)), Fraction(0))
                      for j in range(width)}
        span = exact_preimage.ExactRowSpan()
        for i, row in enumerate(rows):
            span.add(row, i)
        answer = span.solve(target)
        original, augmented = rank(rows, width), rank(rows + [target], width)
        assert len(span.pivots) == original
        assert (answer['status'] == 'exact-preimage') == (original == augmented)
        if answer['status'] == 'exact-preimage':
            for j in range(width):
                assert sum((factor * rows[i].get(j, 0) for i, factor in answer['coefficients'].items()), Fraction(0)) == target.get(j, 0)
        results.append({'case': case, 'rank': original, 'augmented_rank': augmented,
                        'status': answer['status']})
    failures = {}
    try:
        exact_preimage.ExactRowSpan().add({0: 1.5}, 0)
    except TypeError:
        failures['floating_point_rejected'] = True
    span = exact_preimage.ExactRowSpan(operation_limit=1)
    span.add({0: 1, 1: 1}, 0)
    try:
        span.add({0: 1, 1: 2}, 1)
    except exact_preimage.Unresolved:
        failures['resource_cap_unresolved'] = True
    failures['empty_target'] = exact_preimage.ExactRowSpan().solve({})['status'] == 'exact-preimage'
    failures['nonzero_target_empty_span'] = exact_preimage.ExactRowSpan().solve({0: 1})['status'] == 'unresolved'
    assert len(failures) == 4 and all(failures.values())
    alphabet = [(a, b, tuple(t)) for a, b, t in registration['native_controls']['alphabet']]
    native_results = []
    for length in registration['native_controls']['ordered_trace_lengths']:
        for letters in product(alphabet, repeat=length):
            sign, source = native.canonical((letters,))
            if not sign:
                continue
            target = dict(native.differential(source))
            if not target:
                continue
            assert not native.q(target)
            answer = exact_preimage.native_preimage(target, native, max_sources=1000, wall_limit=30)
            assert answer['status'] == 'exact-preimage'
            primitive = answer.pop('primitive')
            assert native.q(primitive) == target
            native_results.append({'source': native.encoded(source), 'target_terms': len(target),
                                   'primitive_terms': len(primitive), **answer})
            if len(native_results) == 12:
                break
        if len(native_results) == 12:
            break
    assert len(native_results) == 12
    return {'schema': 'exact-primitive-generic-controls-v1', 'passed': True,
            'matrix_cases': results, 'failure_controls': failures, 'native_cases': native_results,
            'wall_ns': time.monotonic_ns() - start, 'CPU_ns': time.process_time_ns() - cpu,
            'peak_rss_KiB': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            'source_sha256': {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                              for p in [HERE / 'exact_preimage.py', Path(__file__),
                                        HERE / 'PREIMAGE_CONTROL_REGISTER.json']},
            'score_claim': 0, 'new_finite_rank_target_computed': False}


if __name__ == '__main__':
    result = run()
    (HERE / 'PREIMAGE_CONTROLS.json').write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'passed': result['passed'], 'matrix_cases': len(result['matrix_cases']),
                      'native_cases': len(result['native_cases']), 'wall_ns': result['wall_ns']}))
