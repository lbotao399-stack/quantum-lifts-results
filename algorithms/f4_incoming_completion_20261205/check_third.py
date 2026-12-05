"""Full-coefficient controls against the unchanged integer third-jet oracle."""
import os
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'
import argparse
import hashlib
import json
from pathlib import Path
import resource
import sys
import time
import numpy as np
from third_bank import recipes
from third_batch import ThirdBatch, exact_action_recipe, literal_trace
from third_jet import OpenedThirdJet

HERE = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(library, output):
    if output.exists():
        raise ValueError('control receipts are immutable')
    resource.setrlimit(resource.RLIMIT_CPU, (180, 185))
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024**3, 2 * 1024**3))
    bank, cases = recipes(64, 202612052)
    indices = [next(i for i, row in enumerate(bank) if len(row['traces']) == count) for count in (1, 2, 3)]
    checks = []
    for prime in (1009, 1013):
        engine = ThirdBatch((202612071, 202612072), prime, library, cache_size=8000)
        originals = [OpenedThirdJet(seed, prime) for seed in engine.seeds]
        for index in indices:
            recipe = bank[index]
            source, action = engine.evaluate(recipe['traces'])
            exact_terms = exact_action_recipe(recipe['traces'])
            for point, original in enumerate(originals):
                expected = original.evaluate(recipe['traces'])
                assert np.array_equal(source[point], expected['third_jet_coordinates'])
                assert np.array_equal(action[point], expected['Q0_second_jet_coordinates'])
                assert expected['Q0_squared'] == 0
                # A separately expanded full word derivative is evaluated by
                # the original scalar exterior-algebra implementation.
                scalar = literal_trace.LiteralTrace(engine.seeds[point], prime, with_derivation=False)
                expanded = sum(term['coefficient'] * scalar.evaluate(term['traces']).get(1, 0) for term in exact_terms) % prime
                assert expanded == expected['Q0']
                scalar.clear()
                checks.append({'prime': prime, 'point_seed': engine.seeds[point], 'recipe_index': index,
                               'trace_lengths': recipe['trace_lengths'], 'source_coordinates': 208,
                               'action_coordinates': 312, 'complete_coefficients_equal': True,
                               'literal_derivative_scalar_equal': True, 'Q0_squared_zero': True})
            for original in originals:
                original.clear()
        engine.close()
    result = {'schema': 'F4-batched-third-jet-controls-v1', 'passed': True,
              'checks': checks, 'complete_coordinate_comparisons': len(checks) * 520,
              'all_42_trace_cases_enumerated': len(cases) == 42, 'universal_bound_sum': 2346,
              'code_sha256': {name: sha(HERE / name) for name in ('third_batch.py', 'third_bank.py', 'check_third.py')},
              'native_input_sha256': sha(HERE.parent / 'f4_resume_20261204/native26.json.gz'),
              'library_sha256': sha(library), 'process_cpu_seconds': time.process_time(),
              'peak_rss_bytes': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
              'scope': 'Complete coefficients for three fixed control recipes at two points and two primes; no invariant-basis claim.',
              'score_points': 0}
    output.write_text(json.dumps(result, sort_keys=True, indent=2) + '\n')
    print(json.dumps({'passed': True, 'coordinates': result['complete_coordinate_comparisons'],
                      'process_cpu_seconds': result['process_cpu_seconds']}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--library', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    run(args.library, args.output)
