#!/usr/bin/env python3
"""Authenticate and compose the complete Sp4 incoming/outgoing certificates.

This stdlib guard does not replace the independent native reconstruction.
It refuses partial extended-rank receipts and rechecks both decisive minors.
The formal outgoing conclusion retains the audited Cartan-image theorem.
"""
import argparse
import gzip
import hashlib
import io
import json
from itertools import combinations
from pathlib import Path
import random
import tarfile
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OLD = HERE.parent / 'sp4_incoming_20261204'
OUTGOING = HERE.parent / 'sp4_outgoing_20261204'
BOUNDARY = HERE.parent / 'sp4_incoming_completion_20261205'
P = 1000003


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def determinant(matrix):
    rows = [list(row) for row in matrix]
    value = 1
    for column in range(len(rows)):
        pivot = next((i for i in range(column, len(rows)) if rows[i][column] % P), None)
        assert pivot is not None, 'singular advertised minor'
        if pivot != column:
            rows[column], rows[pivot] = rows[pivot], rows[column]
            value = -value
        entry = rows[column][column] % P
        value = value * entry % P
        inverse = pow(entry, -1, P)
        for i in range(column + 1, len(rows)):
            factor = rows[i][column] * inverse % P
            if factor:
                rows[i][column + 1:] = [(a - factor * b) % P for a, b in
                                       zip(rows[i][column + 1:], rows[column][column + 1:])]
                rows[i][column] = 0
    return value % P


def pinned_files(items, base):
    for item in items:
        path = base / item['path']
        assert path.stat().st_size == item['bytes'], str(path)
        assert sha(path) == item['sha256'], str(path)


def archived_boundary():
    manifest = read(OLD / 'FROZEN_INPUTS_ARCHIVE.json')
    pinned_files(manifest['parts'], OLD)
    raw = b''.join((OLD / item['path']).read_bytes() for item in manifest['parts'])
    assert len(raw) == manifest['bytes']
    assert hashlib.sha256(raw).hexdigest() == manifest['sha256']
    expected = {item['path']: item for item in manifest['members']}
    content = {}
    with tarfile.open(fileobj=io.BytesIO(raw), mode='r:gz') as stream:
        for member in stream.getmembers():
            assert member.isfile() and member.name in expected and member.name not in content
            data = stream.extractfile(member).read()
            item = expected[member.name]
            assert len(data) == item['bytes']
            assert hashlib.sha256(data).hexdigest() == item['sha256']
            content[member.name] = data
    assert set(content) == set(expected)
    source = json.loads(content['packed-rank-Y11.json'])
    independent = json.loads(content['independent-packed-Y11.json'])
    assert independent['source_sha256'] == hashlib.sha256(content['packed-rank-Y11.json']).hexdigest()
    assert independent['passed'] and independent['certified_rank_lower_bound'] == 115
    assert source['prime'] == P and source['length'] == 11
    assert source['weight'] == [0, 0, 8, 3, 3] and source['buckets'] == 384
    assert len(source['rows']) == len(source['selected_recipes']) == len(independent['rows']) == 115
    assert all(len(row) == 384 and all(type(v) is int and 0 <= v < P for v in row)
               for row in source['rows'])
    columns = source['minor']['columns']
    assert len(columns) == len(set(columns)) == source['minor']['order'] == 115
    assert all(type(j) is int and 0 <= j < 384 for j in columns)
    value = determinant([[row[j] for j in columns] for row in source['rows']])
    assert value == source['minor']['determinant'] == independent['minor']['determinant'] == 988456
    assert all(row['index'] == i and row['all_functionals_identical']
               for i, row in enumerate(independent['rows']))
    for path, digest in source['original_source_pins'].items():
        assert sha(ROOT / path) == digest, path
    return source, independent


def extended_boundary(inherited, inherited_independent):
    manifest = read(BOUNDARY / 'BOUNDARY_MANIFEST.json')
    pinned_files(manifest['files'], ROOT)
    source_path = BOUNDARY / 'boundary-rank116.json'
    source = read(source_path)
    independent = read(BOUNDARY / 'independent/boundary-rank116-review.json')
    assert independent['passed'] and independent['rational_rank_lower_bound'] == 116
    assert independent['source_packet_sha256'] == sha(source_path)
    assert source['prime'] == P and source['weight'] == [0, 0, 8, 3, 3]
    assert source['length'] == 11 and source['rank_lower_bound'] == 116
    assert len(source['rows']) == len(source['selected_recipes']) == 116
    assert source['rows'][:115] == inherited['rows']
    assert all(len(row) == 384 and all(type(v) is int and 0 <= v < P for v in row)
               for row in source['rows'])
    keys = ('pattern', 'letters', 'source_terms_mod_prime', 'image_terms_mod_prime')
    for old, new in zip(inherited['selected_recipes'], source['selected_recipes']):
        assert {key: old[key] for key in keys} == {key: new[key] for key in keys}
    assert source['selected_recipes'][115] == independent['new_column_recipe']
    assert independent['inherited_full_image_coordinates'] == inherited_independent['full_image_coordinates']
    assert independent['all_inherited_functionals_matched'] == 44160
    assert independent['all_inherited_mathematical_recipes_matched'] is True
    assert independent['new_exact_source_terms'] == 9159
    assert independent['new_exact_image_terms'] == 28582
    assert independent['new_modular_functionals_matched'] == 384
    for key in ('new_full_exact_differential_reconstructed', 'new_exact_nilpotence',
                'new_source_exact_highest_equations',
                'integer_modular_source_and_image_full_coefficient_match'):
        assert independent[key] is True
    assert independent['integer_modular_scale'] == 999859
    assert independent['verifier_sha256'] == sha(BOUNDARY / 'independent/verify_boundary_extension.py')
    assert independent['independent_helper_sha256'] == sha(BOUNDARY / 'independent/verify_exact_identity_action.py')
    assert independent['new_exact_packet_sha256'] == sha(BOUNDARY / 'independent/new-boundary-independent-exact.json.gz')
    assert source['native_pins'] == independent['native_pins'] == inherited['original_source_pins']
    for path, digest in source['native_pins'].items():
        assert sha(ROOT / path) == digest, path
    columns = source['minor']['columns']
    assert len(columns) == len(set(columns)) == 116
    assert all(type(j) is int and 0 <= j < 384 for j in columns)
    value = determinant([[row[j] for j in columns] for row in source['rows']])
    assert value == source['minor']['determinant'] == independent['minor']['determinant'] == 877617
    assert independent['minor']['order'] == 116 and independent['minor']['prime'] == P
    audit = read(HERE / 'partition_replay/boundary116-replay-audit.json')
    assert audit['passed'] and audit['fresh_replay_exit_code'] == 0
    assert audit['external_manifest_sha256'] == sha(BOUNDARY / 'BOUNDARY_MANIFEST.json')
    assert audit['external_manifest_files_authenticated'] == len(manifest['files']) == 20
    assert audit['fresh_replay_math_identical_to_published_review'] is True
    assert audit['fresh_exact_polynomial_packet_identical'] is True
    variable_fields = {'cpu_ns', 'wall_ns', 'peak_rss_kib'}
    assert {key: val for key, val in audit['fresh_replay'].items() if key not in variable_fields} == {
        key: val for key, val in independent.items() if key not in variable_fields}
    comparison = audit['complete_integer_source_and_image_comparison']
    assert comparison['passed'] and comparison['source_terms'] == 9159 and comparison['image_terms'] == 28582
    for filename, digest in audit['additional_import_pin'].items():
        assert sha(ROOT / filename) == digest, filename
    return source, independent


def main(output):
    started = time.process_time_ns()
    plan = read(HERE / 'cartan-extension-plan.json')
    source = read(HERE / 'extended-rank.json')
    independent = read(HERE / 'independent-extended-partitioned.json')
    assert plan['prime'] == P and plan['goal'] == 196
    assert plan['Cartan_points'] == 16 and plan['Cartan_positive_colours'] == 6
    assert plan['Cartan_point_seeds'] == list(range(202612046600, 202612046616))
    assert sha(HERE / 'cartan_extension.py') == plan['code_sha256']
    for path, digest in plan['dependencies'].items():
        assert sha(OLD / path) == digest, path
    inherited_boundary, inherited_boundary_independent = archived_boundary()
    boundary, boundary_independent = extended_boundary(inherited_boundary, inherited_boundary_independent)
    expected_pins = {'plan_sha256': sha(HERE / 'cartan-extension-plan.json'),
                     'code_sha256': plan['code_sha256'], 'dependencies': plan['dependencies'],
                     'native_inputs': inherited_boundary['original_source_pins']}
    assert source['pins'] == expected_pins
    assert {key: independent['pins'][key] for key in expected_pins} == expected_pins
    assert independent['pins']['source_sha256'] == sha(HERE / 'extended-rank.json')
    assert independent['original_full_goal'] == 196
    assert independent['original_full_goal_achieved'] is False
    assert independent['complete_incoming_decision'] is False
    assert independent['schema'] == 'independent-sp4-partitioned-augmented-rank-lower-bound-v1'
    assert independent['verification_phase_paths_relative_to'] == 'partition_replay'
    assert sha(HERE / independent['verifier_relativepath']) == independent['pins']['verifier_sha256']
    assert sha(HERE / independent['partition_plan_relativepath']) == independent['pins']['partition_plan_sha256']
    assembled_rows = []
    next_index = 0
    for phase in independent['verification_phases']:
        path = HERE / 'partition_replay' / phase['file']
        assert sha(path) == phase['sha256'], path
        stage = read(path)
        first, stop = phase['range']
        assert first == next_index and first < stop <= 195
        assert len(stage['rows']) == stop - first
        assert [row['index'] for row in stage['rows']] == list(range(first, stop))
        assert stage['runs'] == phase['runs']
        for run in stage['runs']:
            assert run['cpu_ns'] > 0 and run['wall_ns'] > 0 and run['peak_rss_kib'] > 0
        assembled_rows.extend(stage['rows'])
        next_index = stop
    assert next_index == 195 and assembled_rows == independent['rows']
    row_digest = hashlib.sha256(json.dumps(assembled_rows, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
    assert row_digest == independent['completed_rows_sha256']
    assert source['prime'] == P and source['length'] == 12 and source['weight'] == [0, 0, 8, 3, 3]
    assert source['image_buckets'] == 384 and source['cartan_points'] == 16
    assert source['complete_goal'] is False and source['goal'] == 196
    assert independent['passed'] is True and independent['verified_rows'] == 195
    assert independent['certified_rank_lower_bound'] == 195
    assert len(source['rows']) == len(source['selected_recipes']) == len(independent['rows']) == 195
    assert all(len(row) == 400 and all(type(v) is int and 0 <= v < P for v in row)
               for row in source['rows'])
    subsets = tuple(sorted(s for length in range(1, 4) for s in combinations(range(3), length)))
    assignments = []
    for seed in plan['Cartan_point_seeds']:
        rng = random.Random(seed)
        point = []
        for subset in subsets:
            values = []
            for _ in range(6):
                if len(subset) == 1:
                    values.append([rng.randrange(P), 0, 0, 0])
                elif len(subset) == 2:
                    values.append([0, rng.randrange(P), rng.randrange(P), 0])
                else:
                    values.append([0, 0, 0, rng.randrange(P)])
            point.append(values)
        assignments.append(point)
    assert source['cartan_assignments'] == assignments
    for index, (recipe, row) in enumerate(zip(source['selected_recipes'], independent['rows'])):
        assert type(recipe['pattern']) is int and recipe['pattern'] in (0, 1, 2)
        assert len(recipe['letters']) == 12
        assert all(type(code) is int and 0 <= code <= 6 for code in recipe['letters'])
        assert [sum(i in subsets[code] for code in recipe['letters']) for i in range(3)] == [8, 3, 3]
        assert row['index'] == index and row['recipe'] == recipe and row['complete_row_identical'] is True
        assert row['source_terms'] == recipe['source_terms'] and row['image_terms'] == recipe['image_terms']
        assert all(len(row[key]) == 64 and all(c in '0123456789abcdef' for c in row[key])
                   for key in ['source_polynomial_sha256', 'image_polynomial_sha256'])
    columns = source['minor']['columns']
    assert len(columns) == len(set(columns)) == source['minor']['order'] == 195
    assert all(type(j) is int and 0 <= j < 400 for j in columns)
    value = determinant([[row[j] for j in columns] for row in source['rows']])
    assert value == source['minor']['determinant'] == independent['minor']['determinant'] == 919103
    assert independent['minor'] == source['minor']
    assert independent['minor']['order'] == 195 and source['prime'] == P
    assert independent['full_image_functionals_checked'] == 195 * 384
    assert independent['Cartan_functionals_checked'] == 195 * 16
    assert independent['total_values_compared'] == 78000
    assert independent['full_native_source_coordinates'] == sum(row['source_terms'] for row in independent['rows'])
    assert independent['full_native_image_coordinates'] == sum(row['image_terms'] for row in independent['rows'])
    assert independent['full_native_source_coordinates'] == 4614471
    assert independent['full_native_image_coordinates'] == 3941062

    method_manifest = read(HERE / 'I10_AND_METHOD_MANIFEST.json')
    for name, record in method_manifest['files'].items():
        path = HERE / name
        assert sha(path) == record['sha256'] and path.stat().st_size == record['bytes'], path
    i10 = read(HERE / 'i10-independent.json')
    assert i10['passed'] and i10['exact_rational_rank'] == 16
    assert i10['bound_on_Q0_I11_rank'] == 116
    assert i10['complete_image_terms_compared'] == 274429
    assert i10['full_native_nilpotence_rows'] == 16
    assert i10['independent_minor_determinant'] == 372995

    characters = read(OLD / 'receipts/independent-characters.json')
    formal = read(OLD / 'receipts/independent-formal.json')
    assert characters['passed'] and formal['passed']
    assert [(r['length'], r['total']) for r in characters['records']] == [(10, 5023), (11, 9389), (12, 9155)]
    assert [(r['length'], r['complete_dimension']) for r in formal['records']] == [(10, 5039), (11, 9521)]
    dimension_path = HERE / 'partition_replay/dimension-receipt.json'
    dimension = read(dimension_path)
    assert dimension['passed'] and dimension['identity_dimension'] == 311
    assert dimension['universal_dimension'] == 9466 and dimension['finite_dimension'] == 9155
    assert dimension['identity_dimensions_by_fermion_degree'] == {'0': 29, '2': 282}
    assert dimension['plan_sha256'] == sha(HERE / 'partition_replay/DIMENSION_PLAN.json')
    assert dimension['inherited_finite_character_receipt_sha256'] == sha(OLD / 'receipts/independent-characters.json')
    for filename, digest in dimension['source_sha256'].items():
        assert sha(ROOT / filename) == digest, filename
    assert [(r['symplectic_rank'], r['native_length'], r['total']) for r in dimension['records']] == [(4, 12, 9155), (12, 12, 9466)]
    basis_path = HERE / 'identity-basis-311.json.gz'
    basis = json.loads(gzip.decompress(basis_path.read_bytes()))
    assert basis['schema'] == 'complete-Sp4-I12-native-rational-recipe-basis-116-plus-195-v1'
    assert basis['passed'] and basis['complete'] and basis['dimension'] == 311
    assert basis['complete_identity_space_dimension'] == 311 and basis['codimension'] == 0
    assert basis['boundary_subspace_dimension'] == 116 and basis['combined_map_rank'] == 195
    assert basis['weight_dotted_first'] == [0, 0, 8, 3, 3] and basis['length'] == 12
    assert basis['aggregate_scientific_fields_identical_to_fresh_join'] is True
    assert basis['combined_certificate']['source_sha256'] == sha(HERE / 'extended-rank.json')
    assert basis['combined_certificate']['independent_sha256'] == sha(HERE / 'independent-extended-partitioned.json')
    assert basis['combined_certificate']['minor'] == independent['minor']
    assert basis['boundary_certificate']['sha256'] == sha(BOUNDARY / 'boundary-rank116.json')
    assert basis['boundary_certificate']['independent_sha256'] == sha(BOUNDARY / 'independent/boundary-rank116-review.json')
    assert basis['boundary_certificate']['fresh_audit_sha256'] == sha(HERE / 'partition_replay/boundary116-replay-audit.json')
    assert basis['dimension_certificate']['sha256'] == sha(dimension_path)
    assert sha(ROOT / basis['exporter_relativepath']) == basis['exporter_sha256']
    assert len(basis['vectors']) == 311
    for index, vector in enumerate(basis['vectors']):
        assert vector['index'] == index and vector['result_length'] == 12
        if index < 116:
            assert vector['definition'] == 'Q0(highest(Pfaffian recipe))'
            assert vector['source_length'] == 11 and vector['boundary_source_row'] == index
            assert vector['recipe'] == boundary['selected_recipes'][index]
        else:
            assert vector['definition'] == 'highest(Pfaffian recipe)'
            assert vector['source_length'] == 12 and vector['combined_source_row'] == index - 116
            assert vector['recipe'] == source['selected_recipes'][index - 116]
            assert vector['full_source_modular_polynomial_sha256'] == independent['rows'][index - 116]['source_polynomial_sha256']
    assert basis['vectors'][115]['auxiliary_integer_realization']['basis_vector_rescaled'] is False
    acyclic = formal['exact_acyclic_sectors'][0]
    assert (acyclic['length'], acyclic['incoming_rank'], acyclic['outgoing_rank'],
            acyclic['rational_cohomology_dimension']) == (11, 3767, 5754, 0)
    for length, rank in [(10, 3767), (11, 5754)]:
        minor = read(OLD / f'receipts/formal-rank-Y{length}.json')
        assert minor['prime'] == P and minor['rank'] == rank and minor['determinant'] % P
    first = read(OUTGOING / 'FIRST_TARGET_MANIFEST.json')
    last = read(OUTGOING / 'LAST_TARGET_MANIFEST.json')
    pinned_files(first['files'], ROOT)
    pinned_files(first['inherited_inputs'], ROOT)
    pinned_files(last['files'], ROOT)
    assert (first['finite_dimension'], first['finite_incoming_rank'],
            first['finite_outgoing_rank'], first['finite_cohomology_dimension']) == (13035, 10491, 2544, 0)
    last_independent = read(OUTGOING / 'last_target_work/independent.json')
    assert last_independent['accepted'] and last_independent['complete_cohomology_dimension'] == 26
    assert (last_independent['rank'], last_independent['determinant']) == (253, 217073)
    primitive_path = HERE.parent / 'sp4_discovery_20261204/PRIMITIVE_CERTIFICATE.json'
    primitive = read(primitive_path)
    assert primitive['passed'] and primitive['status'] == 'complete_native_classical_primitive_certificate'
    assert primitive['declared_seed_domain']['native_flavour_first_weight'] == [7, 2, 2, 1, 1]
    assert primitive['parent_transport']['exact_coefficientwise_return_scalar'] == '72'
    pinned_files(primitive['artifact_pins'], primitive_path.parent)
    assert 9521 - 3767 - 5754 == 0 and 311 - 195 == 116
    assert 3767 - (132 - 116) == 3751 and 5754 - 116 == 5638
    assert 9389 - 3751 - 5638 == 0 and 13035 - 10491 - 2544 == 0
    assert 1451 - 1198 - 227 == 26
    paths = [HERE / name for name in ['cartan_extension.py', 'cartan-extension-plan.json',
             'extended-rank.json', 'independent-extended-partitioned.json', 'verify_closure.py',
             'I10_AND_METHOD_MANIFEST.json', 'i10-independent.json']]
    paths += [BOUNDARY / name for name in ['BOUNDARY_MANIFEST.json', 'boundary-rank116.json',
              'independent/boundary-rank116-review.json']]
    paths += [HERE / name for name in ['partition_replay/boundary116-replay-audit.json',
              'partition_replay/DIMENSION_PLAN.json', 'partition_replay/dimension-receipt.json',
              'partition_replay/dimension_receipt.py', independent['verifier_relativepath'],
              independent['partition_plan_relativepath']]]
    paths += [basis_path, ROOT / basis['exporter_relativepath']]
    paths += [HERE / 'SURVIVAL_PROOF.md',
              HERE.parent / 'symplectic_family_20261204/charge_manifest.py',
              HERE.parent / 'quantum_ring_strict_audit_20261204/THEOREM_AUDIT.md']
    paths += [OLD / 'FROZEN_INPUTS_ARCHIVE.json', primitive_path,
              OUTGOING / 'FIRST_TARGET_MANIFEST.json', OUTGOING / 'LAST_TARGET_MANIFEST.json',
              OUTGOING / 'last_target_work/independent.json']
    paths += [OLD / 'receipts' / name for name in ['independent-characters.json',
              'independent-formal.json', 'formal-rank-Y10.json', 'formal-rank-Y11.json']]
    result = {'schema': 'sp4-complete-certificate-composition-116-plus-195-v1', 'passed': True,
              'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in paths},
              'independent_extended_minor': {'order': 195, 'prime': P, 'determinant': value},
              'independent_boundary_minor': {'order': 116, 'prime': P, 'determinant': 877617},
              'complete_incoming_source': {'dimension': 9389, 'incoming_rank': 3751,
                  'outgoing_rank': 5638, 'cohomology_dimension': 0},
              'complete_rational_identity_basis_dimension': 311,
              'full_native_source_coordinates_replayed': independent['full_native_source_coordinates'],
              'full_native_image_coordinates_replayed': independent['full_native_image_coordinates'],
              'extended_functional_entries_compared': 195 * 400,
              'inherited_boundary_image_coordinates_replayed': inherited_boundary_independent['full_image_coordinates'],
              'fresh_exact_boundary_image_coordinates_replayed': boundary_independent['new_exact_image_terms'],
              'first_outgoing_target_cohomology': 0, 'last_outgoing_target_cohomology': 26,
              'last_outgoing_target_Cartan_kernel_on_cohomology': 0,
              'higher_incoming_orders_absent_from': 2, 'higher_outgoing_orders_absent_from': 3,
              'formal_conclusion_assumption': 'The audited pagewise Cartan-image theorem and formal kernel assumptions remain required; see SURVIVAL_PROOF.md.',
              'independence_scope': 'Both stored minors recomputed with stdlib integers; complete native replay is the separately authenticated independent receipt. Inherited full computations are authenticated, not rerun here.',
              'physical_claim': False, 'quantum_product_independence_claim': False,
              'explicit_O1_O2_arrays_supplied': False, 'new_score_points': 0,
              'cpu_ns': time.process_time_ns() - started}
    if output:
        output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path)
    main(parser.parse_args().out)
