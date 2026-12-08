#!/usr/bin/env python3
"""Export the complete 116+195 rational identity basis after both replays.

The original rational highest-projection convention is retained in all 311
recipes. The separately supplied integer realization of the new boundary
is authenticated as auxiliary evidence; it does not rescale a basis vector.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from join import determinant

HERE = Path(__file__).resolve().parent
PACKET = HERE.parent
ROOT = PACKET.parents[1]
OLD = PACKET.parent / 'sp4_incoming_20261204'
BOUNDARY = PACKET.parent / 'sp4_incoming_completion_20261205'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def authenticate(path, digest):
    assert sha(path) == digest, path
    return json.loads(path.read_text())


def mathematical_recipe(recipe):
    return {key: recipe[key] for key in ('letters', 'pattern', 'source_terms_mod_prime', 'image_terms_mod_prime')}


def main(work, output):
    archive = json.loads((OLD / 'FROZEN_INPUTS_ARCHIVE.json').read_text())
    members = {item['path']: item for item in archive['members']}
    old_path = work / 'packed-rank-Y11.json'
    old_review_path = work / 'independent-packed-Y11.json'
    old = authenticate(old_path, members[old_path.name]['sha256'])
    old_review = authenticate(old_review_path, members[old_review_path.name]['sha256'])
    assert old_review['passed'] and old_review['certified_rank_lower_bound'] == 115
    assert old_review['minor']['order'] == old['minor']['order'] == 115
    assert old_review['minor']['determinant'] == old['minor']['determinant'] == 988456

    manifest_path = BOUNDARY / 'BOUNDARY_MANIFEST.json'
    manifest = json.loads(manifest_path.read_text())
    for entry in manifest['files']:
        path = ROOT / entry['path']
        assert path.stat().st_size == entry['bytes'] and sha(path) == entry['sha256'], path
    assert manifest['exact_result']['rank_lower_bound'] == 116
    boundary_path = BOUNDARY / 'boundary-rank116.json'
    boundary_review_path = BOUNDARY / 'independent/boundary-rank116-review.json'
    boundary = json.loads(boundary_path.read_text())
    boundary_review = json.loads(boundary_review_path.read_text())
    assert boundary['rank_lower_bound'] == boundary_review['rational_rank_lower_bound'] == 116
    assert boundary_review['passed'] and boundary_review['minor']['order'] == 116
    assert boundary['minor']['determinant'] == boundary_review['minor']['determinant'] == 877617
    assert boundary_review['source_packet_sha256'] == sha(boundary_path)
    assert boundary_review['inherited_rank115_input_sha256'] == sha(old_path)
    assert boundary_review['inherited_independent_receipt_sha256'] == sha(old_review_path)
    assert boundary_review['archive_sha256'] == archive['sha256']
    assert boundary_review['native_pins'] == boundary['native_pins'] == old['original_source_pins']
    assert boundary_review['all_inherited_functionals_matched'] == 115 * 384
    assert boundary_review['all_inherited_mathematical_recipes_matched'] is True
    assert boundary_review['integer_modular_source_and_image_full_coefficient_match'] is True
    assert boundary_review['new_full_exact_differential_reconstructed'] is True
    assert boundary_review['new_exact_nilpotence'] is True
    assert boundary_review['new_source_exact_highest_equations'] is True
    assert boundary_review['new_modular_functionals_matched'] == 384
    assert boundary['rows'][:115] == old['rows']
    assert len(boundary['rows']) == len(boundary['selected_recipes']) == 116
    assert all(len(row) == 384 and all(type(v) is int and 0 <= v < 1000003 for v in row)
               for row in boundary['rows'])
    for previous, current in zip(old['selected_recipes'], boundary['selected_recipes'][:115]):
        assert mathematical_recipe(previous) == mathematical_recipe(current)
    assert boundary['selected_recipes'][115] == boundary_review['new_column_recipe']
    columns = boundary['minor']['columns']
    assert len(columns) == len(set(columns)) == 116
    assert all(type(col) is int and 0 <= col < 384 for col in columns)
    assert determinant([[row[col] for col in columns] for row in boundary['rows']]) == 877617
    exact_path = BOUNDARY / 'independent/new-boundary-independent-exact.json.gz'
    assert sha(exact_path) == boundary_review['new_exact_packet_sha256']
    exact = json.loads(gzip.decompress(exact_path.read_bytes()))
    assert len(exact['source']) == boundary_review['new_exact_source_terms'] == 9159
    assert len(exact['image']) == boundary_review['new_exact_image_terms'] == 28582
    assert exact['source_digest'] == boundary_review['new_source_digest']
    assert exact['image_digest'] == boundary_review['new_image_digest']
    assert exact['integer_modular_scale'] == boundary_review['integer_modular_scale'] == 999859

    source_path = PACKET / 'extended-rank.json'
    review_path = PACKET / 'independent-extended-partitioned.json'
    source = json.loads(source_path.read_text())
    review = json.loads(review_path.read_text())
    assert not source['complete_goal'] and source['goal'] == 196
    assert review['passed'] and review['certified_rank_lower_bound'] == 195
    assert review['schema'] == 'independent-sp4-partitioned-augmented-rank-lower-bound-v1'
    assert review['verifier_relativepath'] == 'partition_replay/continuation3/join.py'
    assert review['partition_plan_relativepath'] == 'partition_replay/continuation3/PLAN.json'
    assert review['pins']['verifier_sha256'] == sha(PACKET / review['verifier_relativepath'])
    assert review['pins']['partition_plan_sha256'] == sha(PACKET / review['partition_plan_relativepath'])
    with tempfile.TemporaryDirectory(prefix='sp4-basis-join-') as temporary_directory:
        rebuilt_path = Path(temporary_directory) / 'rejoined.json'
        subprocess.run([sys.executable, str(PACKET / review['verifier_relativepath']),
                        '--out', str(rebuilt_path)], check=True, capture_output=True,
                       text=True, timeout=30)
        rebuilt = json.loads(rebuilt_path.read_text())
    received = json.loads(json.dumps(review))
    for record in (received, rebuilt):
        for key in ('join_CPU_ns', 'join_wall_ns', 'join_peak_RSS_KiB'):
            del record['resources'][key]
    assert received == rebuilt, 'The supplied aggregate must equal a fresh complete join in every scientific field'
    assert review['pins']['source_sha256'] == sha(source_path)
    assert len(source['rows']) == len(source['selected_recipes']) == len(review['rows']) == 195
    assert source['minor'] == review['minor']
    assert source['minor']['order'] == 195 and source['minor']['determinant'] == 919103
    assert source['pins'] == {key: review['pins'][key] for key in source['pins']}
    for path, digest in boundary['native_pins'].items():
        assert sha(ROOT / path) == digest, path
    assert boundary['native_pins'] == source['pins']['native_inputs']
    assert tuple(boundary['weight']) == tuple(source['weight']) == (0, 0, 8, 3, 3)
    assert boundary['prime'] == source['prime'] == 1000003
    assert boundary['length'] == 11 and source['length'] == 12

    dimension_path = HERE / 'dimension-receipt.json'
    dimension = authenticate(dimension_path, '4c4d77b2d2fe8460864eef55dc1e6cfa65b4ca44341d475c95fc5203e69f4a53')
    dimension_plan_path = HERE / 'DIMENSION_PLAN.json'
    dimension_plan = authenticate(dimension_plan_path, dimension['plan_sha256'])
    assert dimension['passed'] and dimension['identity_dimension'] == 311
    assert dimension['source_sha256'] == dimension_plan['source_sha256']
    for path, digest in dimension['source_sha256'].items():
        assert sha(ROOT / path) == digest, path
    assert dimension['finite_dimension'] == 9155 and dimension['universal_dimension'] == 9466
    assert dimension['identity_dimensions_by_fermion_degree'] == {'0': 29, '2': 282}
    assert dimension_plan['native_length'] == 12
    assert dimension_plan['flavour_first_weight'] == [8, 3, 3, 0, 0]
    assert dimension_plan['symplectic_ranks'] == [4, 12]
    assert 9466 - 9155 == 29 + 282 == 311

    fresh_audit_path = HERE / 'boundary116-replay-audit.json'
    fresh_audit = json.loads(fresh_audit_path.read_text())
    assert fresh_audit['passed'] and fresh_audit['fresh_replay_exit_code'] == 0
    assert fresh_audit['fresh_replay_math_identical_to_published_review'] is True
    assert fresh_audit['fresh_exact_polynomial_packet_identical'] is True
    assert fresh_audit['external_manifest_sha256'] == sha(manifest_path)
    assert fresh_audit['fresh_replay']['source_packet_sha256'] == sha(boundary_path)
    assert fresh_audit['fresh_replay']['minor'] == boundary_review['minor']
    for path, digest in fresh_audit['additional_import_pin'].items():
        assert sha(ROOT / path) == digest, path

    vectors = []
    for index, recipe in enumerate(boundary['selected_recipes']):
        assert len(recipe['letters']) == 11 and recipe['pattern'] == 0
        assert all(type(letter) is int and 0 <= letter < 7 for letter in recipe['letters'])
        vector = {'index': index, 'definition': 'Q0(highest(Pfaffian recipe))',
                  'source_length': 11, 'result_length': 12,
                  'boundary_source_row': index, 'recipe': recipe}
        if index == 115:
            vector['auxiliary_integer_realization'] = {
                'file': str(exact_path.relative_to(ROOT)), 'sha256': sha(exact_path),
                'integer_source_digest': exact['source_digest'],
                'integer_image_digest': exact['image_digest'],
                'integer_to_rational_modular_scale': 999859,
                'basis_vector_rescaled': False,
                'note': 'This is the existing primitive-integer projector realization, compared coefficient by coefficient with the original rational projector modulo the prime. The basis vector is defined by the unchanged rational recipe.'}
        vectors.append(vector)
    for index, recipe in enumerate(source['selected_recipes']):
        assert len(recipe['letters']) == 12 and recipe['pattern'] in (0, 1, 2)
        assert review['rows'][index]['recipe'] == recipe
        vectors.append({'index': 116 + index, 'definition': 'highest(Pfaffian recipe)',
                        'source_length': 12, 'result_length': 12,
                        'combined_source_row': index, 'recipe': recipe,
                        'full_source_modular_polynomial_sha256': review['rows'][index]['source_polynomial_sha256']})
    assert len(vectors) == 116 + 195 == 311
    result = {
        'schema': 'complete-Sp4-I12-native-rational-recipe-basis-116-plus-195-v1',
        'passed': True, 'group': 'Sp4', 'weight_dotted_first': [0, 0, 8, 3, 3],
        'length': 12, 'dimension': 311, 'complete': True,
        'complete_identity_space_dimension': 311, 'codimension': 0,
        'boundary_subspace_dimension': 116, 'combined_map_rank': 195,
        'letter_encoding': [[0], [0, 1], [0, 1, 2], [0, 2], [1], [1, 2], [2]],
        'recipe_definition': 'The original native polarized rank-four Pfaffian followed by the unchanged ordered rational highest projector. The first 116 vectors additionally receive the full native Q0. The recipes define the vectors over characteristic zero; modular coefficients are their reductions at the registered good prime.',
        'boundary_certificate': {
            'file': str(boundary_path.relative_to(ROOT)), 'sha256': sha(boundary_path),
            'independent_file': str(boundary_review_path.relative_to(ROOT)),
            'independent_sha256': sha(boundary_review_path),
            'manifest_file': str(manifest_path.relative_to(ROOT)), 'manifest_sha256': sha(manifest_path),
            'fresh_audit_file': str(fresh_audit_path.relative_to(ROOT)),
            'fresh_audit_sha256': sha(fresh_audit_path),
            'minor': boundary['minor'],
            'inherited_archive_manifest': str((OLD / 'FROZEN_INPUTS_ARCHIVE.json').relative_to(ROOT)),
            'inherited_archive_sha256': archive['sha256'],
            'inherited_source_sha256': sha(old_path),
            'inherited_independent_sha256': sha(old_review_path)},
        'combined_certificate': {'source_file': source_path.name, 'source_sha256': sha(source_path),
                                 'independent_file': review_path.name, 'independent_sha256': sha(review_path),
                                 'minor': review['minor']},
        'dimension_certificate': {'file': str(dimension_path.relative_to(ROOT)),
                                  'sha256': sha(dimension_path),
                                  'plan_file': str(dimension_plan_path.relative_to(ROOT)),
                                  'plan_sha256': sha(dimension_plan_path),
                                  'universal_dimension': 9466, 'finite_dimension': 9155,
                                  'identity_dimension': 311},
        'exporter_relativepath': str(Path(__file__).relative_to(ROOT)),
        'exporter_sha256': sha(Path(__file__)),
        'aggregate_scientific_fields_identical_to_fresh_join': True,
        'proof': 'All 311 vectors are rational Sp4 identities. The joint full-Q0-feature/Cartan map kills the first 116 and has an independent 195-by-195 minor on the last 195. Applying that map to a linear relation forces the last 195 coefficients to vanish. The independent order-116 boundary minor then forces the first 116 coefficients to vanish. The independently certified complete identity deficit is 311, so this independent family is a complete basis. Its first 116 vectors are exactly the joint-map kernel.',
        'vectors': vectors,
        'scope': 'Complete identity basis at this fixed native charge and length. Finite-source cohomology and formal quantum survival are composed in the separate exact-sequence proof. No quantum-product independence or physical protection claim is made by this basis artifact.'}
    temporary = output.with_name(output.name + '.tmp')
    temporary.write_bytes(gzip.compress((json.dumps(result, sort_keys=True, separators=(',', ':')) + '\n').encode(), mtime=0))
    temporary.replace(output)
    print(json.dumps({'passed': True, 'dimension': 311, 'complete': True,
                      'boundary_determinant': 877617, 'combined_determinant': 919103}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, default=PACKET / 'work')
    parser.add_argument('--out', type=Path, default=PACKET / 'identity-basis-311.json.gz')
    args = parser.parse_args()
    main(args.work, args.out)
