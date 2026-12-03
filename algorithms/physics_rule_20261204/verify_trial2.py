#!/usr/bin/env python3
"""Execute every sector of the separately committed second prediction trial.

The independent target receives only N and m. The wrapper compares its full
native multiplicities against the frozen predictions after the target exits.
Every result and failure is retained; no target is replaced or omitted.
"""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
REGISTRATION_COMMIT = '56c311f429143cf76844b077e6c97c066af1b0ee'
REGISTRATION_SHA256 = '106327097e25f7a695239d6a3153df29071949aba7c3814bce81326e384f9635'
TARGET_SHA256 = '5e991e5487c76b61d2f6dabb56d1a7011a79b0d58248f68197c8f2eed578c6a9'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(output):
    registration = HERE / 'registration-trial2.json'
    if digest(registration) != REGISTRATION_SHA256:
        raise ValueError('Second trial registration changed')
    registered = json.loads(registration.read_text())
    if digest(HERE / 'rule.py') != registered['unchanged_predictor_sha256']:
        raise ValueError('The frozen prediction rule changed')
    if digest(HERE / 'orbit_verifier.cpp') != TARGET_SHA256:
        raise ValueError('The independently reviewed native target changed')
    tasks = registered['held_out_sectors']
    assert len(tasks) == 12
    assert len({(row['group'], tuple(row['theta']), row['Y']) for row in tasks}) == 12
    first_trial = json.loads((HERE / 'prediction_verification.json').read_text())
    assert first_trial['passed'] and first_trial['training_successes'] == 12
    assert first_trial['registration_sha256'] == registered['prior_trial']['registration_sha256']
    started = time.monotonic_ns()
    records, failures = [], []
    with tempfile.TemporaryDirectory(prefix='scalar-trial2-') as tmp:
        executable = Path(tmp) / 'orbit_verifier'
        subprocess.run(['c++', '-O3', '-std=c++17', str(HERE / 'orbit_verifier.cpp'),
                        '-o', str(executable)], check=True, capture_output=True)
        for N in (4, 5, 6):
            group = [row for row in tasks if row['group'] == f'SU({N})']
            charges = [row['theta'][0] for row in group]
            assert charges == [20, 21, 22, 23]
            for row, m in zip(group, charges):
                assert row['theta'] == [m] * 3 and row['n_plus'] == row['n_minus'] == 0
                assert (row['Y'], row['j'], row['gauge_algebra_rank']) == (3*m, 6*m, N-1)
            before = resource.getrusage(resource.RUSAGE_CHILDREN)
            begin = time.monotonic_ns()
            actual = subprocess.run([str(executable), str(N), *map(str, charges)],
                                    text=True, capture_output=True)
            elapsed = time.monotonic_ns() - begin
            after = resource.getrusage(resource.RUSAGE_CHILDREN)
            record = dict(group=f'SU({N})', target_arguments=[N, *charges],
                          exit_code=actual.returncode, wall_nanoseconds=elapsed,
                          child_cpu_seconds=after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,
                          peak_child_rss_kib=after.ru_maxrss,
                          stdout_sha256=hashlib.sha256(actual.stdout.encode()).hexdigest())
            try:
                if actual.returncode:
                    raise RuntimeError(actual.stderr)
                answer = json.loads(actual.stdout)
                if answer['colours'] != N or len(answer['sectors']) != len(group):
                    raise ValueError('Independent target omitted a complete requested sector')
                record['target_receipt'] = answer
                record['comparisons'] = []
                for predicted, computed in zip(group, answer['sectors']):
                    m = predicted['theta'][0]
                    agrees = (computed['m'], computed['Y'], computed['j']) == (m, 3*m, 6*m)
                    for key in ('complete_classical_multiplicity', 'complete_formal_survivor_multiplicity'):
                        agrees = agrees and computed[key] == predicted['predicted_'+key]
                    comparison = dict(m=m, j=6*m,
                                      predicted_multiplicity=predicted['predicted_complete_classical_multiplicity'],
                                      complete_multiplicity=computed['complete_classical_multiplicity'],
                                      agrees=agrees,
                                      counts_toward_beyond_frontier=predicted['counts_toward_four_beyond_frozen_frontier'])
                    record['comparisons'].append(comparison)
                    if not agrees:
                        failures.append(dict(group=f'SU({N})', comparison=comparison))
            except (RuntimeError, ValueError, KeyError) as error:
                record['error'] = str(error)
                record['raw_stdout'] = actual.stdout
                failures.append(dict(group=f'SU({N})', error=str(error)))
            records.append(record)
    comparisons = [c for row in records for c in row.get('comparisons', [])]
    beyond = [c for c in comparisons if c['counts_toward_beyond_frontier']]
    structural_requirements = (len(comparisons) == 12 and len(beyond) == 4
                               and any(c['complete_multiplicity'] > 0 for c in beyond)
                               and len({c['complete_multiplicity'] for c in comparisons}) >= 2)
    result = dict(passed=not failures and structural_requirements,
                  trial_id=2, registration_commit=REGISTRATION_COMMIT,
                  registration_sha256=REGISTRATION_SHA256,
                  target_code_commit=REGISTRATION_COMMIT,
                  prior_trial_retained_with_F_D04_credit=0,
                  held_out_successes=sum(c['agrees'] for c in comparisons),
                  held_out_sector_count=len(tasks), beyond_frontier_count=len(beyond),
                  distinct_gauge_algebra_ranks=[3, 4, 5],
                  target_reads_rule_or_expected_values=False,
                  independent_algorithm='Literal monomial-multiset integer DP; no cycle index, Schur character, or Jacobi--Trudi determinant',
                  native_completeness_proof='native_proof.md',
                  formal_survival_proof='native_proof.md#all-perturbative-orders-and-all-correction-freedom',
                  physical_comparison_limit='Complete registered scalar native sector; untwisted physical interpretation retains the stated comparison hypothesis.',
                  code_sha256={p.name: digest(p) for p in [HERE/'orbit_verifier.cpp', HERE/'verify_trial2.py', HERE/'rule.py']},
                  original_training_receipt_sha256=digest(HERE/'prediction_verification.json'),
                  records=records, failures=failures,
                  total_wall_nanoseconds=time.monotonic_ns()-started)
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: result[k] for k in ('passed', 'trial_id', 'held_out_successes', 'beyond_frontier_count', 'failures')}))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=HERE/'prediction_verification-trial2.json')
    args = parser.parse_args()
    if not verify(args.out)['passed']:
        raise SystemExit(1)
