"""Independent complete interval/source-chain and literal overlap review.

No production module or native coefficient evaluator is imported.  The full
structural inventory is the separately executed, authenticated root inventory.
Rational action/source rows are checked arithmetically, not freshly evaluated.
"""
from fractions import Fraction
from hashlib import sha256
import argparse
import gc
import gzip
import json
from pathlib import Path
import resource
import time

from first_image_inventory import require, word_from_json, compact_digest
from first_image_saved_inventory import authenticate as authenticate_inventory
from first_image_saved_inventory import PACKET, PACKET_HASH, REVIEW, REVIEW_HASH


ROOT = Path(__file__).resolve().parents[4]
HERE = 'algorithms/higher_lifts_20261211/'
REVIEW_DIR = 'research-roadmap/unified/reviews/2026-12-11-higher-lifts/'
WORKER = HERE + 'source_interval_worker.py'
WORKER_HASH = 'd6b1c97fa851374206c8aa9589bfdf7e1d0e75d4864ceb20770eb8bd3915c227'
WEIGHTS = HERE + 'resume_first_image.py'
WEIGHTS_HASH = 'd4339c4c442bed62a75eb7e7fb9ecbafa5c60362e2f516989d9567dddc845bb9'
FRAME = HERE + 'so19-joint-frame.json.gz'
FRAME_HASH = '17b9a7cd028e900f1f474e0912063f441cb14ded8549479dcdfca94cebe2c620'
FRAME_REVIEW = REVIEW_DIR + 'joint-frame-review.json'
FRAME_REVIEW_HASH = 'f5914e09c7a4f47458c5cb06c78a28489cb9d57bd5279201dbbb902408d901e4'
PREFIX_CONTROL = HERE + 'so19-source-acceleration-control.json.gz'
PREFIX_CONTROL_HASH = '4f0ebf8f017dc5e786a668cdcf127132f66b6f8326fdda06c54f5d433dcfee7e'
REFERENCE = HERE + 'so19-source-prefix-continuation-1-43250.json.gz'
REFERENCE_HASH = 'da866a6c632152420a09f413b020701da0bff7bcf06d5a41e22274c4a32c39f6'
BINARY = HERE + 'compiled/so19_source_convolution.so'
BINARY_HASH = '77a2a884a9517813febdc872e8f35b9d6d5a4666857952b14f33a49c33153f77'
NATIVE_REVIEW = REVIEW_DIR + 'NATIVE_CONVOLUTION_REVIEW.md'
NATIVE_REVIEW_HASH = '0be239eef4970a86f4a67da888dbaec59c7460a66af284f29a3c01e24ed09953'
NATIVE_CONTROLS = {
    HERE + 'so19-cached-convolution-kernel-control.json.gz':
        ('8b1a8138a6d101cd0316bc37bc12c805f04e01f6dec90fa607f0b300667ccfb6', 7059, 50, True),
    HERE + 'so19-cached-convolution-prefix-control.json.gz':
        ('0f551abfeef678e267d1f0dc6cd9525c6db7f746d826805dc0469063821428a2', 0, 1000, False),
}
HELPERS = {
    REVIEW_DIR + 'first_image_inventory.py':
        'a9d2364450a10dfdcc9f4f34106995afb6d3e492b7e4e23e67db36ccc8aa21af',
    REVIEW_DIR + 'first_image_saved_inventory.py':
        '6c96bf4fb5e32fe3b2553ffa1a5817d81edade7173c4c59f689e46e69d2b5b54',
}


def digest(path):
    value = sha256()
    with Path(path).open('rb') as stream:
        for data in iter(lambda: stream.read(1 << 20), b''):
            value.update(data)
    return value.hexdigest()


class Authentication:
    def __init__(self, root=ROOT):
        self.root = root.resolve()
        self.files = {}

    def path(self, name):
        value = (self.root / name).resolve()
        require(value.is_relative_to(self.root), 'An authenticated path leaves the repository')
        return value

    def keep(self, name, expected):
        require(name not in self.files or self.files[name] == expected, 'Conflicting immutable hashes')
        self.files[name] = expected

    def file(self, name, expected):
        require(digest(self.path(name)) == expected, 'Immutable file changed: ' + name)
        self.keep(name, expected)

    def record(self, name, expected=None):
        raw = self.path(name).read_bytes()
        actual = sha256(raw).hexdigest()
        require(expected is None or actual == expected, 'Immutable packet changed: ' + name)
        self.keep(name, actual)
        return json.loads(gzip.decompress(raw) if name.endswith('.gz') else raw)

    def snapshot(self, before, after, combined=None):
        require(before == after, 'A frozen source snapshot changed during execution')
        for name, expected in before.items():
            self.file(name, expected)
            if combined is not None:
                require(name not in combined or combined[name] == expected, 'Source snapshots disagree')
                combined[name] = expected

    def finish(self):
        for name, expected in self.files.items():
            require(digest(self.path(name)) == expected, 'Immutable file changed during review: ' + name)


def authenticate_common(auth, packet):
    require(packet['schema'] == 'complete-native-so19-parent-orbit-interval-v1'
            and packet['status'] == 'complete_native_interval', 'The interval has not completed')
    require(packet['source_parameters'] == {'N': 19, 'p': 10, 'r': 5}
            and packet['full_ordered_dimension'] == 59169
            and packet['frame_sha256'] == FRAME_HASH, 'Different native target or full frame')
    coordinates = packet['coordinates']
    require(len(coordinates) == len(set(coordinates)) == len(packet['values']) == 152,
            'The interval does not retain all 152 distinct coordinates')
    require(all(type(index) is int and 0 <= index < 59169 for index in coordinates),
            'An interval coordinate is outside the complete ordered basis')
    require(packet['worker_source_path'] == WORKER and packet['worker_source_sha256'] == WORKER_HASH
            and packet['cache_interval'] == 128, 'The interval uses an unreviewed worker version')
    for name in ('full_first_image_decision', 'complete_first_image_constructed',
                 'higher_differential_decision', 'performance_gate_claim'):
        require(packet[name] is False, 'An interval overstates its scientific scope')
    for name, expected in {WORKER: WORKER_HASH, WEIGHTS: WEIGHTS_HASH, FRAME: FRAME_HASH,
                           NATIVE_REVIEW: NATIVE_REVIEW_HASH, BINARY: BINARY_HASH, **HELPERS}.items():
        auth.file(name, expected)
    frame_review = auth.record(FRAME_REVIEW, FRAME_REVIEW_HASH)
    require(frame_review['passed'] is True and frame_review['joint_packet_sha256'] == FRAME_HASH
            and frame_review['complete_ordered_coordinates'] == 59169
            and frame_review['joint_kernel_dimension'] == 152
            and frame_review['all_three_raising_residuals_zero'] is True
            and frame_review['complete_152_coordinate_identity'] is True,
            'The complete simultaneous invariant frame is not independently accepted')
    combined = {WORKER: WORKER_HASH, WEIGHTS: WEIGHTS_HASH}
    require(packet['prefix_review_path'] == PREFIX_CONTROL
            and packet['prefix_review_sha256'] == PREFIX_CONTROL_HASH, 'The fixed prefix control changed')
    prefix = auth.record(PREFIX_CONTROL, PREFIX_CONTROL_HASH)
    require(prefix['status'] == 'passed_complete_fixed_prefix_acceleration_control'
            and len(prefix['rows']) == prefix['prescribed_prefix_row_count'] == 1000
            and prefix['source_mismatches'] == [] and prefix['full_action_mismatches'] == []
            and prefix['full_first_image_decision'] is False and prefix['performance_gate_claim'] is False,
            'The prescribed complete source/action control failed')
    auth.snapshot(prefix['source_snapshot_before'], prefix['source_snapshot_after'], combined)
    auth.snapshot(prefix['acceleration_snapshot_before'], prefix['acceleration_snapshot_after'], combined)
    original_sources = prefix['source_snapshot_before']
    auth.file(prefix['checkpoint_path'], prefix['checkpoint_sha256'])
    del prefix
    require(packet['native_convolution_controls'] == {k: v[0] for k, v in NATIVE_CONTROLS.items()},
            'The native convolution controls changed')
    source_hashes, wrapper_hashes, binary_hashes = set(), set(), set()
    for name, (expected, offset, count, all_convolutions) in NATIVE_CONTROLS.items():
        control = auth.record(name, expected)
        require(control['status'] == 'passed_complete_native_convolution_control'
                and control['row_offset'] == offset and control['prescribed_row_count'] == count
                and len(control['rows']) == count and len(control['boundary_controls']) == 13
                and control['source_mismatches'] == [] and control['convolution_mismatches'] == []
                and control['native_failures'] == []
                and control['full_first_image_decision'] is False and control['performance_gate_claim'] is False
                and control['convolution_statistics']['every_convolution_compared'] is all_convolutions
                and control['convolution_statistics']['packed_input_cache']['every_reuse_has_exact_content_check'] is True,
                'An exact native convolution control failed or has changed scope')
        auth.snapshot(control['source_snapshot_before'], control['source_snapshot_after'], combined)
        auth.file(control['checkpoint_path'], control['checkpoint_sha256'])
        source_hashes.add(control['compilation']['source_sha256'])
        wrapper_hashes.add(control['compilation']['wrapper_sha256'])
        binary_hashes.add(control['compilation']['binary_sha256'])
        del control
    compilation = packet['native_compilation']
    require(source_hashes == {compilation['source_sha256']}
            and wrapper_hashes == {compilation['wrapper_sha256']}
            and binary_hashes == {compilation['binary_sha256']} == {BINARY_HASH}
            and compilation['compiler_child_user_seconds'] >= 0
            and compilation['compiler_child_system_seconds'] >= 0,
            'The actual interval source or binary differs from the accepted controls')
    require(packet['independent_inventory_path'] == PACKET and packet['independent_inventory_sha256'] == PACKET_HASH
            and packet['independent_inventory_review_path'] == REVIEW
            and packet['independent_inventory_review_sha256'] == REVIEW_HASH,
            'The interval uses a different independent full inventory')
    inventory_review = auth.record(REVIEW, REVIEW_HASH)
    auth.snapshot(inventory_review['source_snapshot_before'], inventory_review['source_snapshot_after'], combined)
    require(packet['source_snapshot_before'] == packet['source_snapshot_after'] == combined,
            'The interval does not authenticate every original, native and inventory source')
    auth.snapshot(packet['source_snapshot_before'], packet['source_snapshot_after'])
    return original_sources


def exact_rows(rows, coordinates, positions, start, stop, explicit_indices):
    """Full row-domain checks and independent rational contraction sums."""
    sums = dict.fromkeys(coordinates, Fraction())
    indexed, previous, nonzero = {}, start - 1, 0
    for row in rows:
        require(set(row) == ({'orbit_index'} if explicit_indices else set())
                | {'parent', 'source_coefficient', 'weights'}, 'Unexpected or omitted row fields')
        parent = word_from_json(row['parent'])
        require(parent in positions, 'A contraction parent is outside the full independent inventory')
        position = positions[parent]
        require(previous < position < stop and position >= start, 'An orbit row repeats or leaves its interval')
        require(not explicit_indices or (type(row['orbit_index']) is int and row['orbit_index'] == position),
                'A retained row has an incorrect absolute orbit index')
        previous = position
        source = Fraction(row['source_coefficient'])
        require(str(source) == row['source_coefficient'], 'A source coefficient is not a canonical exact rational')
        nonzero += bool(source)
        require(row['weights'], 'A zero-action orbit was represented by a retained query row')
        seen, last = set(), -1
        for coordinate, value in row['weights']:
            coefficient = Fraction(value)
            require(type(coordinate) is int and coordinate in sums and coordinate not in seen
                    and coordinate > last and coefficient != 0 and str(coefficient) == value,
                    'An action weight is duplicated, unordered, zero or outside the full frame')
            seen.add(coordinate)
            last = coordinate
            sums[coordinate] += source * coefficient
        indexed[position] = row
    return indexed, sums, nonzero


def audit_interval(packet, groups, coverage):
    start, stop = packet['interval_start'], packet['interval_stop']
    require(type(start) is int and type(stop) is int and 0 <= start < stop <= 109393
            and packet['next_orbit_index'] == stop and packet['processed_orbit_count'] == stop - start,
            'The declared half-open interval was not completely evaluated')
    require(packet['complete_inventory_coverage'] == coverage, 'Complete inventory counts changed')
    ordered = list(groups.items())
    require(packet['interval_group_sha256'] == compact_digest(ordered[start:stop])
            and packet['interval_parent_transform_count'] == sum(len(maps) for _, maps in ordered[start:stop]),
            'The complete interval parent/transform inventory changed')
    positions = {parent: index for index, (parent, _) in enumerate(ordered)}
    indexed, sums, nonzero = exact_rows(packet['contraction_rows'], packet['coordinates'], positions, start, stop, True)
    zeros = packet['zero_action_orbit_indices']
    require(all(type(index) is int for index in zeros) and zeros == sorted(set(zeros))
            and sorted(list(indexed) + zeros) == list(range(start, stop)),
            'Retained and explicitly zero-action orbits are not a disjoint complete interval')
    require(packet['nonzero_source_orbits'] == nonzero
            and packet['zero_source_query_rows'] == len(indexed) - nonzero
            and packet['zero_quantum_action_orbits'] == len(zeros), 'The complete interval counts disagree')
    require(len(packet['values']) == 152
            and [sums[index] for index in packet['coordinates']] == [Fraction(value) for value in packet['values']],
            'The complete exact 152-coordinate interval sum is incorrect')
    return indexed, sums, positions


def run(args):
    require(not args.out.exists(), 'Review output already exists')
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024**3, 2 * 1024**3))
    resource.setrlimit(resource.RLIMIT_CPU, (300, 300))
    start_cpu, start_wall = time.process_time_ns(), time.monotonic_ns()
    auth = Authentication()
    source = str(Path(__file__).resolve().relative_to(ROOT))
    auth.file(source, digest(__file__))
    packet_name = str(args.candidate.resolve().relative_to(ROOT))
    candidate = auth.record(packet_name)
    original_sources = authenticate_common(auth, candidate)
    require((candidate['interval_start'], candidate['interval_stop']) == (14500, 14600),
            'This prescribed overlap control is exactly [14500,14600)')
    print(json.dumps({'stage': 'source_controls_authenticated'}), flush=True)
    groups, coverage, structural, files = authenticate_inventory(ROOT, candidate['coordinates'], FRAME_HASH, FRAME_REVIEW_HASH)
    for name, expected in files.items():
        auth.keep(name, expected)
    actual, sums, positions = audit_interval(candidate, groups, coverage)
    del groups
    gc.collect()
    reference = auth.record(REFERENCE, REFERENCE_HASH)
    require(reference['status'] == 'complete_parent_inventory_running_native_contractions'
            and reference['completed_quantum_action_orbits'] == 43250
            and reference['source_parameters'] == candidate['source_parameters']
            and reference['coordinates'] == candidate['coordinates']
            and reference['frame_sha256'] == FRAME_HASH
            and reference['source_snapshot_before'] == original_sources,
            'The preserved sequential reference differs from the declared source and frame')
    saved, all_sums, nonzero = exact_rows(reference['contraction_rows'], candidate['coordinates'], positions, 0, 43250, False)
    require(len(reference['values']) == 152 and nonzero == reference['nonzero_source_orbits']
            and [all_sums[index] for index in candidate['coordinates']] == [Fraction(value) for value in reference['values']],
            'The preserved complete sequential prefix sum is incorrect')
    expected = {index: row for index, row in saved.items() if 14500 <= index < 14600}
    require(set(actual) == set(expected), 'An overlap retained row or zero-action omission differs')
    for index in expected:
        require({k: v for k, v in actual[index].items() if k != 'orbit_index'} == expected[index],
                'An overlap parent, source coefficient or full action differs at orbit ' + str(index))
    expected_zeros = sorted(set(range(14500, 14600)) - set(expected))
    require(candidate['zero_action_orbit_indices'] == expected_zeros, 'The exact zero-action overlap positions differ')
    _, expected_sums, _ = exact_rows(list(expected.values()), candidate['coordinates'], positions, 14500, 14600, False)
    require(sums == expected_sums, 'The 152 complete interval sums differ from the original sequential prefix')
    auth.finish()
    result = {'schema': 'independent-complete-native-interval-control-v1', 'passed': True,
        'status': 'passed_complete_native_interval_overlap', 'candidate_path': packet_name,
        'candidate_sha256': auth.files[packet_name], 'worker_source_path': WORKER, 'worker_source_sha256': WORKER_HASH,
        'reference_path': REFERENCE, 'reference_sha256': REFERENCE_HASH,
        'half_open_orbit_interval': [14500, 14600], 'complete_retained_rows_compared': len(expected),
        'complete_zero_action_positions_compared': len(expected_zeros),
        'complete_interval_coordinates_recomputed': 152,
        'complete_reference_prefix_rows_checked': len(saved), 'complete_reference_prefix_coordinates_recomputed': 152,
        'independent_inventory': structural, 'authenticated_files': auth.files,
        'all_literal_parent_source_and_action_rows_equal': True, 'all_exact_coordinate_sums_equal': True,
        'source_coefficients_independently_reevaluated': False, 'quantum_coefficients_independently_reevaluated': False,
        'complete_first_image_constructed': False, 'higher_differential_decision': False, 'performance_gate_claim': False,
        'processor_nanoseconds': time.process_time_ns() - start_cpu,
        'elapsed_nanoseconds': time.monotonic_ns() - start_wall,
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'scope': 'Complete arithmetic and literal overlap of one prescribed 100-orbit interval, with all 152 sums and every zero-action position checked against the immutable sequential prefix. All frozen source, binary, complete structural inventory and exact-control hashes are authenticated. Native Q1 and source coefficients are shared producer evidence, not independently reevaluated.'}
    with args.out.open('x') as stream:
        json.dump(result, stream, indent=2)
        stream.write('\n')
    print(json.dumps({key: result[key] for key in ('status', 'complete_retained_rows_compared',
        'complete_zero_action_positions_compared', 'complete_interval_coordinates_recomputed', 'processor_nanoseconds', 'peak_rss_kib')}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--candidate', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    run(parser.parse_args())
