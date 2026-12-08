"""Durably replay every selected Albert row with the separate integer oracle."""
import os
for name in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[name] = '1'
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import resource
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def atomic(path, data):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(data, sort_keys=True, indent=2) + '\n')
    temporary.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--receipt', type=Path, required=True)
    parser.add_argument('--plan', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--start', type=int, default=0)
    parser.add_argument('--stop', type=int, required=True)
    parser.add_argument('--cpu-seconds', type=int, required=True)
    args = parser.parse_args()
    assert 30 <= args.cpu_seconds <= 2400
    resource.setrlimit(resource.RLIMIT_CPU, (args.cpu_seconds - 10, args.cpu_seconds))
    resource.setrlimit(resource.RLIMIT_AS, (1024**3, 1024**3))
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    assert not args.out.exists(), 'A completed or partial replay receipt is immutable; use a distinct suffix replay.'
    source = json.loads(args.receipt.read_text())
    plan = json.loads(args.plan.read_text())
    assert args.start < args.stop <= len(source['completed'])
    assert json.loads((HERE / 'full-replay-first48.json').read_text())['passed']
    rows = [row for row in source['completed'][args.start:args.stop] if row['candidate_id'] in source['certificate']['added_candidate_ids']]
    bank_path = ROOT / 'algorithms/f4_native_checkpoint_20261204/albert_bank/candidates.json'
    paths = [HERE / 'integer_reverse_right.cpp', HERE / 'oracle_right.py', HERE / 'check.py', HERE / 'replay_right.py',
             HERE / 'RIGHT_REPLAY_PLAN.json', HERE / 'runtime/integer_reverse_right.so', bank_path, args.plan,
             HERE / 'full-replay-first48.json', HERE / 'full-replay-first48-registration.json',
             HERE / 'RIGHT_CONTROLS.json', args.receipt,
             ROOT / 'algorithms/f4_resume_20261204/native26.json.gz',
             ROOT / 'algorithms/f4_native_checkpoint_20261204/albert_bank/cubic.json']
    pins = {str(path.resolve().relative_to(ROOT)): digest(path) for path in paths}
    for row in rows:
        for key in ('native_gradient', 'middle_preimage', 'right_middle_preimage', 'middle_boundary'):
            path = args.receipt.parent / row[key]['file']
            assert digest(path) == row[key]['sha256']
            pins[str(path.resolve().relative_to(ROOT))] = digest(path)
    registration = {'schema': 'f4-full-integer-replay-registration-v1', 'sha256': pins,
        'source_receipt_sha256_at_snapshot': digest(args.receipt), 'original_completed_count': len(source['completed']),
        'source_rows': rows, 'point_seeds': plan['point_seeds'], 'prime': plan['prime'],
        'candidate_ids': [row['candidate_id'] for row in rows], 'registered_before_replay': True,
        'inherited_591_native_rows': 'Original543 plus independently completedfirst48, reused withoutclaimingfreshreplay.'}
    regpath = args.out.with_name(args.out.stem + '-registration.json')
    atomic(regpath, registration)
    report = {'schema': 'f4-full-independent-integer-replay-v1', 'status': 'running', 'passed': False,
        'registration_sha256': digest(regpath), 'candidate_ids': registration['candidate_ids'],
        'completed': [], 'matched_gradient_coordinates': 0, 'matched_preimage_coordinates': 0,
        'matched_scalars': 0, 'matched_right_source_coordinates': 0, 'matched_boundary_coordinates': 0, 'source_receipt_sha256_at_snapshot': digest(args.receipt),
        'scope': 'Every retained coordinate of each listed new native row is reconstructed independently; original591 rows are explicitly reused.'}
    try:
        import numpy as np
        from oracle_right import IntegerRightOracle
        oracle = IntegerRightOracle(HERE / 'runtime/integer_reverse_right.so', plan['prime'])
        bank = json.loads(bank_path.read_text())
        for row in rows:
            expected = {}
            for key in ('native_gradient', 'middle_preimage', 'right_middle_preimage', 'middle_boundary'):
                decoded = gzip.decompress((args.receipt.parent / row[key]['file']).read_bytes())
                assert hashlib.sha256(decoded).hexdigest() == row[key]['raw_sha256']
                expected[key] = np.frombuffer(decoded, dtype='<u2').reshape(row[key]['shape'])
            point_records = []
            for point, seed in enumerate(plan['point_seeds']):
                if time.process_time_ns() - cpu > (args.cpu_seconds - 30) * 10**9:
                    raise TimeoutError('Prospective replay soft CPU limit; every finished point remains recorded.')
                before = time.process_time_ns()
                actual = oracle.evaluate(seed, bank['candidates'][row['candidate_id']], bank['half_patterns'])
                assert np.array_equal(actual['gradient'], expected['native_gradient'][point]), ('gradient', row['candidate_id'], point)
                assert np.array_equal(actual['middle_preimage'], expected['middle_preimage'][point]), ('preimage', row['candidate_id'], point)
                assert np.array_equal(actual['right_preimage'], expected['right_middle_preimage'][point]), ('right', row['candidate_id'], point)
                assert np.array_equal(actual['boundary'], expected['middle_boundary'][point]), ('boundary', row['candidate_id'], point)
                assert actual['scalar'] == row['scalar_values'][point]
                record = {'candidate_id': row['candidate_id'], 'point': point, 'seed': seed,
                    'scalar': actual['scalar'], 'gradient_coordinates': 208, 'preimage_coordinates': 312,
                    'gradient_sha256': hashlib.sha256(actual['gradient'].astype('<u2').tobytes()).hexdigest(),
                    'preimage_sha256': hashlib.sha256(actual['middle_preimage'].astype('<u2').tobytes()).hexdigest(),
                    'right_source_sha256': hashlib.sha256(actual['right_preimage'].astype('<u2').tobytes()).hexdigest(),
                    'boundary_sha256': hashlib.sha256(actual['boundary'].astype('<u2').tobytes()).hexdigest(),
                    'CPU_ns': time.process_time_ns() - before}
                point_records.append(record)
                report['completed'].append(record)
                report['matched_gradient_coordinates'] += 208
                report['matched_preimage_coordinates'] += 312
                report['matched_scalars'] += 1
                report['matched_right_source_coordinates'] += 312
                report['matched_boundary_coordinates'] += 312
                report['CPU_ns'] = time.process_time_ns() - cpu
                atomic(args.out, report)
            print(json.dumps({'candidate_id': row['candidate_id'], 'points': len(point_records), 'CPU_ns': report['CPU_ns']}), flush=True)
        assert all(digest(ROOT / path) == value for path, value in pins.items())
        report['status'] = 'complete'
        report['passed'] = True
    except BaseException as error:
        report['status'] = 'stopped'
        report['error'] = repr(error)
        raise
    finally:
        report['CPU_ns'] = time.process_time_ns() - cpu
        report['wall_ns'] = time.monotonic_ns() - wall
        report['peak_RSS_bytes'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
        atomic(args.out, report)
        print(json.dumps({key: value for key, value in report.items() if key != 'completed'}), flush=True)


if __name__ == '__main__':
    main()
