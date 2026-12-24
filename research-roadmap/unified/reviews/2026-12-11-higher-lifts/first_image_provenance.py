"""Independent authentication of the original prefix and continuation chain.

This reads records and exact rational contractions only. It imports no native
producer, does not reevaluate source coefficients, and does not run Q1.
"""
from fractions import Fraction
from hashlib import sha256
import gzip
import json
from pathlib import Path

from first_image_inventory import require, word_from_json


CONTROL_PATH = 'algorithms/higher_lifts_20261211/so19-source-acceleration-control.json.gz'
CONTROL_HASH = '4f0ebf8f017dc5e786a668cdcf127132f66b6f8326fdda06c54f5d433dcfee7e'
ORIGINAL_PATH = 'algorithms/higher_lifts_20261211/so19-source-prefix-native-10501.json.gz'
ORIGINAL_HASH = '6d297a3c27321f37d9d2738182f82291ebac2423e737bb748ad2ce1f83de08cf'
SWITCH_PATH = 'algorithms/higher_lifts_20261211/so19-source-continuation-switch.json'
SWITCH_HASH = '60b89c301a0eba7ec3d744712fd2054a5ba726a20e4a03d1ca4f9d3ca13174b4'
ALLOWED_CONTINUATIONS = {
    'algorithms/higher_lifts_20261211/resume_first_image.py':
        'd4339c4c442bed62a75eb7e7fb9ecbafa5c60362e2f516989d9567dddc845bb9',
}
INVARIANTS = (
    'source_parameters', 'frame_sha256', 'independent_joint_frame_review_sha256',
    'full_ordered_dimension', 'coordinates', 'ordered_representative_count',
    'complete_inverse_parent_count', 'complete_inverse_parent_sha256',
    'odd_active_trace_zero_parents', 'negative_stabilizer_parents',
    'quantum_action_orbit_count', 'complete_parent_transform_sha256',
    'source_permutation_characters', 'source_snapshot_before',
)


def authenticate(root, image):
    """Return the authenticated history, pending prefix checks, and file hashes."""
    root = root.resolve()
    files = {}

    def path_for(name):
        path = (root / name).resolve()
        require(path.is_relative_to(root), 'A provenance path leaves the repository')
        return path

    def authenticated_bytes(name, expected):
        path = path_for(name)
        raw = path.read_bytes()
        require(sha256(raw).hexdigest() == expected,
                'An authenticated provenance file changed: ' + name)
        if name in files:
            require(files[name] == expected, 'One provenance path has conflicting hashes')
        files[name] = expected
        return raw

    def record(name, expected):
        raw = authenticated_bytes(name, expected)
        return json.loads(gzip.decompress(raw) if name.endswith('.gz') else raw)

    switch = record(SWITCH_PATH, SWITCH_HASH)
    require(switch['status'] == 'original_writer_stopped_before_authenticated_continuation'
            and switch['original_exit_code'] == 130
            and switch['checkpoint_path'] == ORIGINAL_PATH
            and switch['checkpoint_sha256'] == ORIGINAL_HASH
            and switch['completed_orbits'] == 10501
            and switch['original_output_sha256'] == ORIGINAL_HASH
            and switch['acceleration_control_path'] == CONTROL_PATH
            and switch['acceleration_control_sha256'] == CONTROL_HASH
            and switch['continuation_source_path'] in ALLOWED_CONTINUATIONS
            and switch['continuation_source_sha256']
            == ALLOWED_CONTINUATIONS[switch['continuation_source_path']]
            and switch['performance_gate_claim'] is False,
            'The immutable original-writer switch record changed')
    authenticated_bytes(switch['original_output_path'], ORIGINAL_HASH)
    authenticated_bytes(switch['original_log_path'], switch['original_log_sha256'])
    control = record(CONTROL_PATH, CONTROL_HASH)
    require(control['status'] == 'passed_complete_fixed_prefix_acceleration_control'
            and control['prescribed_prefix_row_count'] == len(control['rows']) == 1000
            and control['source_mismatches'] == []
            and control['full_action_mismatches'] == []
            and control['full_first_image_decision'] is False
            and control['performance_gate_claim'] is False,
            'The prescribed complete acceleration control is not authenticated')
    before = image['source_snapshot_before']
    require(before == image['source_snapshot_after']
            == control['source_snapshot_before'] == control['source_snapshot_after'],
            'The native definitions differ across the original and continued calculation')
    require(control['acceleration_snapshot_before'] == control['acceleration_snapshot_after'],
            'An acceleration definition changed during its fixed-prefix control')
    for snapshot in (before, control['acceleration_snapshot_before']):
        for name, expected in snapshot.items():
            authenticated_bytes(name, expected)
    measured = control['source_coefficient_cache']
    require(measured['complete_word']['hits'] == 14268
            and measured['complete_word']['misses'] == 12329
            and measured['signed_representative']['hits'] == 4727
            and measured['signed_representative']['misses'] == 7602
            and measured['complete_word']['maximum_entries'] == 32768
            and measured['signed_representative']['maximum_entries'] == 32768,
            'The authenticated first-traversal cache measurements differ')
    control_checkpoint = record(control['checkpoint_path'], control['checkpoint_sha256'])
    require(control_checkpoint['completed_quantum_action_orbits']
            == control['checkpoint_completed_orbits'] == 5501,
            'The fixed-prefix control has a different original checkpoint')
    require(control_checkpoint['source_parameters'] == image['source_parameters']
            and control_checkpoint['source_snapshot_before'] == before,
            'The fixed-prefix control has different native definitions or parameters')
    require(len(image['contraction_rows']) >= 1000
            and len(control_checkpoint['contraction_rows']) >= 1000,
            'A prescribed source-control row disappeared')
    for index, row in enumerate(control['rows']):
        for saved in (control_checkpoint['contraction_rows'][index],
                      image['contraction_rows'][index]):
            require(row['parent'] == saved['parent']
                    and Fraction(row['source_coefficient']) == Fraction(saved['source_coefficient']),
                    'A prescribed source-control parent or exact coefficient changed')

    history = image.get('continuations', [])
    require(history, 'This review requires the approved original-prefix continuation chain')
    pending, summaries = [], []
    for index, segment in enumerate(history):
        start, end = segment['starting_completed_orbits'], segment['completed_orbits']
        require(isinstance(start, int) and isinstance(end, int)
                and 0 < start <= end <= image['quantum_action_orbit_count'],
                'A continuation has an invalid half-open orbit interval')
        if index:
            require(start == history[index - 1]['completed_orbits'],
                    'Continuation intervals have a gap or overlap')
        else:
            require(start == 10501 and segment['checkpoint_path'] == ORIGINAL_PATH
                    and segment['checkpoint_sha256'] == ORIGINAL_HASH,
                    'The approved immutable original prefix changed')
        source = segment['source_path']
        require(source in ALLOWED_CONTINUATIONS
                and segment['source_sha256_before'] == segment['source_sha256_after']
                == ALLOWED_CONTINUATIONS[source],
                'The continuation code version has not passed static review')
        authenticated_bytes(source, ALLOWED_CONTINUATIONS[source])
        require(segment['prefix_review_path'] == CONTROL_PATH
                and segment['prefix_review_sha256'] == CONTROL_HASH
                and segment['replayed_source_coefficient_prefix_rows'] == 1000,
                'The continuation does not use the approved fixed-prefix control')
        checkpoint = record(segment['checkpoint_path'], segment['checkpoint_sha256'])
        require(checkpoint['status'] == 'complete_parent_inventory_running_native_contractions'
                and checkpoint['completed_quantum_action_orbits'] == start
                and checkpoint.get('continuations', []) == history[:index],
                'A continuation checkpoint does not match its complete preceding history')
        for key in INVARIANTS:
            require(checkpoint[key] == image[key],
                    'A complete inventory or source invariant changed at continuation: ' + key)
        require(segment['saved_previous_processor_seconds'] == checkpoint['cpu_seconds']
                and segment['saved_previous_wall_seconds'] == checkpoint['wall_seconds'],
                'A saved process measurement was reassigned at continuation')
        require(segment['complete_inventory_reauthenticated'] is True
                and segment['saved_prefix_action_weights_verified'] == start
                and segment['saved_prefix_values_verified'] is True
                and segment['cache_interval'] == 128,
                'The full prefix action/value replay or cache policy is missing')
        count = len(checkpoint['contraction_rows'])
        require(checkpoint['contraction_rows'] == image['contraction_rows'][:count],
                'A continuation changed a previously saved native contraction')
        pending.append((start, checkpoint))
        summaries.append({
            'half_open_orbit_interval': [start, end],
            'checkpoint_path': segment['checkpoint_path'],
            'checkpoint_sha256': segment['checkpoint_sha256'],
            'source_path': source, 'source_sha256': ALLOWED_CONTINUATIONS[source],
            'preserved_prefix_contraction_rows': count,
            'source_control_rows': 1000,
            'producer_replayed_prefix_action_orbits': start,
            'saved_previous_processor_seconds': segment['saved_previous_processor_seconds'],
            'continuation_processor_seconds': segment['processor_seconds'],
        })
    require(history[-1]['completed_orbits'] == image['completed_quantum_action_orbits']
            == image['quantum_action_orbit_count'],
            'The full continuation chain does not reach the complete native orbit inventory')
    return ({
        'original_prefix_orbits': 10501,
        'original_checkpoint_sha256': ORIGINAL_HASH,
        'writer_switch_receipt_sha256': SWITCH_HASH,
        'retained_original_log_sha256': switch['original_log_sha256'],
        'acceleration_control_sha256': CONTROL_HASH,
        'source_control_rows': 1000,
        'fixed_control_authenticated_without_native_reevaluation': True,
        'first_traversal_cache_measurements': measured,
        'segments': summaries,
        'scope': ('Immutable checkpoint and source-version chain; every saved prefix is preserved. '
                  'The 1000-row source/action replay is authenticated producer evidence. '
                  'This review does not repeat that native replay or infer a total RSS bound.'),
    }, pending, files)


def check_prefix_arithmetic(image, groups, pending):
    """Check every saved boundary sum and its position in the full orbit order."""
    positions = {parent: index for index, parent in enumerate(sorted(groups))}
    coordinates = image['coordinates']
    receipts = []
    for start, checkpoint in pending:
        values = {coordinate: Fraction() for coordinate in coordinates}
        nonzero = 0
        previous = -1
        for row in checkpoint['contraction_rows']:
            parent = word_from_json(row['parent'])
            require(parent in positions, 'A saved prefix parent is outside the complete native inventory')
            position = positions[parent]
            require(previous < position < start,
                    'A saved prefix contraction crosses its half-open interval boundary')
            previous = position
            source = Fraction(row['source_coefficient'])
            nonzero += bool(source)
            seen = set()
            for coordinate, value in row['weights']:
                require(coordinate in values and coordinate not in seen,
                        'A saved prefix has an invalid or duplicated target coordinate')
                seen.add(coordinate)
                values[coordinate] += source * Fraction(value)
        require([values[coordinate] for coordinate in coordinates]
                == [Fraction(value) for value in checkpoint['values']]
                and nonzero == checkpoint['nonzero_source_orbits'],
                'A saved continuation boundary has an incorrect exact accumulated vector')
        receipts.append({'completed_orbits': start,
                         'preserved_contraction_rows': len(checkpoint['contraction_rows']),
                         'independent_exact_coordinate_sums': len(coordinates),
                         'independent_nonzero_source_count': nonzero})
    return receipts


def reauthenticate(root, files):
    for name, expected in files.items():
        require(sha256((root / name).read_bytes()).hexdigest() == expected,
                'A complete provenance-chain file changed during independent review: ' + name)
