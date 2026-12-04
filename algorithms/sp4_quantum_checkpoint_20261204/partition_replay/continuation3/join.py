#!/usr/bin/env python3
"""Authenticate disjoint native replays and independently check their minor.

This standard-library guard does not reconstruct native coefficients. Each
coefficient reconstruction is authenticated through the explicitly adopted
49-row frozen prefix or one of two complete, disjoint worker receipts.
"""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import time

HERE = Path(__file__).resolve().parent
REPLAY = HERE.parent
PACKET = REPLAY.parent
ROOT = PACKET.parents[1]
OLD = PACKET.parent / 'sp4_incoming_20261204'
P = 1000003


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, digest=None):
    if digest is not None:
        assert sha(path) == digest, path
    return json.loads(path.read_text())


def digest_rows(rows):
    raw = json.dumps(rows, sort_keys=True, separators=(',', ':')).encode()
    return hashlib.sha256(raw).hexdigest()


def determinant(matrix):
    a = [[value % P for value in row] for row in matrix]
    result = 1
    for col in range(len(a)):
        pivot = next((row for row in range(col, len(a)) if a[row][col]), None)
        assert pivot is not None, 'Selected minor is singular'
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]
            result = -result % P
        value = a[col][col]
        result = result * value % P
        inverse = pow(value, -1, P)
        for row in range(col + 1, len(a)):
            factor = a[row][col] * inverse % P
            if factor:
                for j in range(col + 1, len(a)):
                    a[row][j] = (a[row][j] - factor * a[col][j]) % P
                a[row][col] = 0
    return result


def validate_rows(data, source, first, stop):
    rows = data['rows']
    assert len(rows) == stop - first
    assert data['completed_rows_sha256'] == digest_rows(rows)
    assert data['verified_rows'] == len(rows)
    for index, row in enumerate(rows, first):
        assert row['index'] == index
        assert row['recipe'] == source['selected_recipes'][index]
        assert row['complete_row_identical'] is True
        assert row['source_terms'] == row['recipe']['source_terms']
        assert row['image_terms'] == row['recipe']['image_terms']
        assert 0 <= row['Cartan_normal_form_terms'] <= row['source_terms']
        for key in ('source_polynomial_sha256', 'image_polynomial_sha256'):
            value = row[key]
            assert len(value) == 64 and all(c in '0123456789abcdef' for c in value)
    assert data['full_native_source_coordinates'] == sum(r['source_terms'] for r in rows)
    assert data['full_native_image_coordinates'] == sum(r['image_terms'] for r in rows)
    assert data['original_full_goal'] == 196
    assert data['original_full_goal_achieved'] is False
    assert data['complete_incoming_decision'] is False
    assert data['runs'] and data['runs'][-1]['rows_at_end'] == len(rows)
    previous = 0
    for run in data['runs']:
        assert previous <= run['rows_at_end'] <= len(rows)
        assert run['cpu_ns'] > 0 and run['wall_ns'] > 0 and run['peak_rss_kib'] > 0
        previous = run['rows_at_end']
    return rows


def main(out):
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    plan_path = HERE / 'PLAN.json'
    plan = load(plan_path)
    assert plan['joiner_sha256'] == sha(Path(__file__))
    assert plan['worker_sha256'] == sha(HERE / 'worker.py')
    assert plan['resource_launcher_sha256'] == sha(HERE / 'run_stage.py')
    old_plan_path = REPLAY / 'PLAN.json'
    old_plan = load(old_plan_path, plan['original_partition_plan_sha256'])
    assert old_plan['worker_sha256'] == sha(REPLAY / 'worker.py')
    assert old_plan['joiner_sha256'] == sha(REPLAY / 'join.py')
    assert old_plan['normalized_verifier_sha256'] == plan['normalized_verifier_sha256']
    assert plan['normalized_verifier_sha256'] == sha(PACKET / 'verify_lower_bound_normalized.py')
    normalized_plan_path = PACKET / 'cartan-normalized-verification-plan.json'
    normalized_plan = load(normalized_plan_path, plan['normalized_plan_sha256'])
    assert normalized_plan['verifier_sha256'] == plan['normalized_verifier_sha256']
    for key, filename in (('normal_form_sha256', 'cartan_normal_form.py'),
                          ('normal_form_proof_sha256', 'CARTAN_NORMAL_FORM_PROOF.md'),
                          ('normal_form_controls_sha256', 'cartan-normal-form-controls.json')):
        assert normalized_plan[key] == sha(PACKET / filename)
    assert load(PACKET / 'cartan-normal-form-controls.json')['passed'] is True
    source_path = PACKET / 'extended-rank.json'
    source = load(source_path, plan['source_sha256'])
    assert normalized_plan['source_sha256'] == sha(source_path)
    assert source['prime'] == P and source['weight'] == [0, 0, 8, 3, 3]
    assert source['length'] == 12 and source['image_buckets'] == 384 and source['cartan_points'] == 16
    assert source['goal'] == 196 and source['complete_goal'] is False
    assert len(source['rows']) == len(source['selected_recipes']) == 195
    assert all(len(row) == 400 and all(type(x) is int and 0 <= x < P for x in row)
               for row in source['rows'])
    assert source['pins']['code_sha256'] == sha(PACKET / 'cartan_extension.py')
    assert source['pins']['plan_sha256'] == sha(PACKET / 'cartan-extension-plan.json')
    for filename, digest in source['pins']['dependencies'].items():
        assert sha(OLD / filename) == digest, filename
    for filename, digest in source['pins']['native_inputs'].items():
        assert sha(ROOT / filename) == digest, filename
    common_pins = {'source_sha256': sha(source_path), **source['pins'],
                   'partial_verification_plan_sha256': sha(normalized_plan_path)}

    prefix_spec = plan['adopted_prefix']
    prefix_path = REPLAY / prefix_spec['file']
    prefix = load(prefix_path, prefix_spec['sha256'])
    assert prefix_spec['start'] == 0 and prefix_spec['stop'] == 49
    assert prefix_spec['sha256'] == old_plan['adopted_prefix']['sha256']
    assert prefix['pins'] == {**common_pins, 'verifier_sha256': plan['normalized_verifier_sha256']}
    assert prefix['passed'] is False
    rows = list(validate_rows(prefix, source, 0, 49))
    phases = [{'name': 'frozen_single_worker_prefix', 'file': prefix_spec['file'],
               'sha256': sha(prefix_path), 'range': [0, 49], 'runs': prefix['runs']}]

    retained = plan['retained_original_job']
    assert retained == {'id': 0, 'start': 49, 'stop': 122, 'file': 'part-0.json', 'preferred_cpu': 6}
    retained_path = REPLAY / retained['file']
    part = load(retained_path)
    old_pins = {**common_pins, 'verifier_sha256': old_plan['worker_sha256'],
                'partition_plan_sha256': sha(old_plan_path)}
    assert part['pins'] == old_pins
    assert part['passed'] is True and part['partition_complete'] is True
    assert part['partition_id'] == 0 and part['start'] == 49 and part['stop'] == 122
    assert part['verified_range'] == [49, 122]
    assert part['global_minor_checked_here'] is False and part['full_certificate_verified'] is False
    checked = validate_rows(part, source, 49, 122)
    assert part['full_image_functionals_checked'] == 384 * 73
    assert part['Cartan_functionals_checked'] == 16 * 73
    assert part['exterior_basis_controls'] == prefix['exterior_basis_controls']
    assert all(run['cpu_affinity'] == [6] for run in part['runs'])
    rows += checked
    phases.append({'name': 'retained_original_partition_0', 'file': retained['file'],
                   'sha256': sha(retained_path), 'range': [49, 122], 'runs': part['runs']})

    partial_spec = plan['adopted_original_partition_1_prefix']
    partial_path = REPLAY / partial_spec['file']
    partial = load(partial_path, partial_spec['sha256'])
    assert partial_spec['start'] == 122 and partial_spec['stop'] == 145
    assert partial['pins'] == old_pins
    assert partial['partition_id'] == 1 and partial['start'] == 122 and partial['stop'] == 195
    assert partial['verified_range'] == [122, 145]
    assert partial['passed'] is False and partial['partition_complete'] is False
    assert partial['global_minor_checked_here'] is False and partial['full_certificate_verified'] is False
    checked = validate_rows(partial, source, 122, 145)
    assert partial['full_image_functionals_checked'] == 384 * 23
    assert partial['Cartan_functionals_checked'] == 16 * 23
    assert partial['exterior_basis_controls'] == prefix['exterior_basis_controls']
    assert all(run['cpu_affinity'] == [7] for run in partial['runs'])
    rows += checked
    phases.append({'name': 'adopted_original_partition_1_prefix', 'file': partial_spec['file'],
                   'sha256': sha(partial_path), 'range': [122, 145], 'runs': partial['runs']})
    next_index = 145

    assert len(plan['jobs']) == 2
    for index, job in enumerate(plan['jobs']):
        assert job['id'] == index and job['start'] == next_index
        assert job['start'] < job['stop'] <= 195
        part_path = HERE / job['output']
        part = load(part_path)
        expected = {**common_pins, 'verifier_sha256': plan['worker_sha256'],
                    'partition_plan_sha256': sha(plan_path)}
        assert part['pins'] == expected
        assert part['passed'] is True and part['partition_complete'] is True
        assert part['partition_id'] == index
        assert part['start'] == job['start'] and part['stop'] == job['stop']
        assert part['verified_range'] == [job['start'], job['stop']]
        assert part['global_minor_checked_here'] is False and part['full_certificate_verified'] is False
        checked = validate_rows(part, source, job['start'], job['stop'])
        assert part['full_image_functionals_checked'] == 384 * len(checked)
        assert part['Cartan_functionals_checked'] == 16 * len(checked)
        assert part['exterior_basis_controls'] == prefix['exterior_basis_controls']
        assert all(run['cpu_affinity'] == [job['preferred_cpu']] for run in part['runs'])
        rows += checked
        phases.append({'name': f'continuation_partition_{index}',
                       'file': str(part_path.relative_to(REPLAY)),
                       'sha256': sha(part_path), 'range': [job['start'], job['stop']],
                       'runs': part['runs']})
        next_index = job['stop']
    assert next_index == len(rows) == 195
    assert [row['index'] for row in rows] == list(range(195))
    columns = source['minor']['columns']
    assert source['minor']['order'] == len(columns) == len(set(columns)) == 195
    assert all(type(col) is int and 0 <= col < 400 for col in columns)
    minor = determinant([[row[col] for col in columns] for row in source['rows']])
    assert minor == source['minor']['determinant'] == normalized_plan['final_minor']['determinant'] == 919103
    assert normalized_plan['final_minor'] == source['minor']
    all_runs = [run for phase in phases for run in phase['runs']]
    result = {
        'schema': 'independent-sp4-partitioned-augmented-rank-lower-bound-v1',
        'passed': True, 'certified_rank_lower_bound': 195,
        'original_full_goal': 196, 'original_full_goal_achieved': False,
        'complete_incoming_decision': False,
        'verifier_relativepath': str(Path(__file__).relative_to(PACKET)),
        'partition_plan_relativepath': str(plan_path.relative_to(PACKET)),
        'verification_phase_paths_relative_to': 'partition_replay',
        'pins': {**common_pins, 'verifier_sha256': sha(Path(__file__)),
                 'worker_sha256': plan['worker_sha256'],
                 'original_worker_sha256': old_plan['worker_sha256'],
                 'normalized_verifier_sha256': plan['normalized_verifier_sha256'],
                 'partition_plan_sha256': sha(plan_path),
                 'original_partition_plan_sha256': sha(old_plan_path)},
        'rows': rows, 'completed_rows_sha256': digest_rows(rows),
        'verified_rows': 195, 'full_image_functionals_checked': 74880,
        'Cartan_functionals_checked': 3120, 'total_values_compared': 78000,
        'full_native_source_coordinates': sum(row['source_terms'] for row in rows),
        'full_native_image_coordinates': sum(row['image_terms'] for row in rows),
        'minor': source['minor'], 'exterior_basis_controls': prefix['exterior_basis_controls'],
        'verification_phases': phases,
        'resources': {'total_native_replay_CPU_ns': sum(run['cpu_ns'] for run in all_runs),
                      'maximum_per_process_peak_RSS_KiB': max(run['peak_rss_kib'] for run in all_runs),
                      'parallel_worker_limit': 3,
                      'wall_time_note': 'Phase wall times are reported separately; overlapping worker wall times are not summed as elapsed time. The RSS statistic is the largest individual process peak, not an aggregate simultaneous peak.',
                      'join_CPU_ns': time.process_time_ns() - cpu,
                      'join_wall_ns': time.monotonic_ns() - wall,
                      'join_peak_RSS_KiB': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss},
        'independence': 'Full native sources and Q0 images reconstructed by the frozen independent 945-matching/root-projector/native-differential path. All 400 row values compared, with exact Cartan normal form and twelve signed-colour dictionary exterior arithmetic. A separately registered continuation split only the uncomputed tail after two clean bounded stages. This joiner checks all five disjoint ranges, metadata, file pins and the selected determinant using only the Python standard library.',
        'scope': 'Rank lower bound 195 only. The original goal 196 is unmet. A complete finite incoming-cohomology decision requires the separate boundary-116 and dimension certificates.'}
    temporary = out.with_name(out.name + '.tmp')
    temporary.write_text(json.dumps(result, sort_keys=True, separators=(',', ':')) + '\n')
    temporary.replace(out)
    print(json.dumps({key: result[key] for key in ('passed', 'certified_rank_lower_bound',
                                                'full_native_source_coordinates', 'full_native_image_coordinates')}))
    print(json.dumps({'determinant': minor, 'resources': result['resources']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=PACKET / 'independent-extended-partitioned.json')
    main(parser.parse_args().out)


