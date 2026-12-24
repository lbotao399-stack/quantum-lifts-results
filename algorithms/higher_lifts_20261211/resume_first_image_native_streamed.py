"""Lifetime-bounded SO19 loader with the same complete native suffix calculation.

Every saved prefix row is authenticated and all prefix sums are recomputed.
The earlier complete 10501-orbit quantum-action replay remains retained;
this continuation does not claim another prefix source or quantum replay.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import argparse
import gc
import gzip
import json
from pathlib import Path
import resource
import time

from first_image_frame import (HERE, compact, pause_if_requested, CyclicDressedRelation,
                               PfaffianCoefficient, natural_leading_terms)
from resume_first_image import decode_word, native_weights
from so11_algebra import inverse_natural_trace
from source_acceleration import SourceCoefficientCache
from source_convolution_native import compile_library
from source_convolution_cached import CachedNativeConvolution

ROOT = HERE.parent.parent


def run(args):
    assert __debug__, 'Assertions are required.'
    cpu, wall = time.process_time(), time.monotonic()
    immutable = {}
    loaded = {}
    memory_checkpoints = []

    def loading(stage):
        point = {'stage': stage, 'processor_seconds': time.process_time() - cpu,
                 'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
        memory_checkpoints.append(point)
        print(json.dumps(point), flush=True)

    def compact_hash(value):
        result = sha256()
        encoder = json.JSONEncoder(separators=(',', ':'))
        for piece in encoder.iterencode(value):
            result.update(piece.encode())
        return result.hexdigest()

    def authenticate(path, expected=None):
        path = Path(path).resolve()
        value = sha256(path.read_bytes()).hexdigest()
        assert expected is None or value == expected, str(path)
        assert path not in immutable or immutable[path] == value, str(path)
        immutable[path] = value
        return value

    def read(path, compressed=False):
        path = Path(path).resolve()
        if path in loaded:
            return loaded[path]
        data = path.read_bytes()
        value = sha256(data).hexdigest()
        assert path not in immutable or immutable[path] == value, str(path)
        immutable[path] = value
        result = json.loads(gzip.decompress(data) if compressed else data)
        if path in (frame_path, checkpoint_path):
            loaded[path] = result
        return result

    def snapshot(before, after):
        assert before == after
        for name, expected in before.items():
            authenticate(ROOT / name, expected)

    frame_path, checkpoint_path = args.frame.resolve(), args.checkpoint.resolve()
    out = args.out.resolve()
    assert not out.exists() and not out.with_suffix('.partial').exists()
    assert args.cache_interval > 0
    loading('before_frame')
    frame = read(frame_path, True)
    loading('frame_loaded')
    record = read(checkpoint_path, True)
    loading('checkpoint_loaded')
    assert frame['status'] == 'complete_exact_flavour_and_dotted_frame'
    assert record['status'] == 'complete_parent_inventory_running_native_contractions'
    assert record['source_parameters'] == {'N': 19, 'p': 10, 'r': 5}
    assert record['frame_sha256'] == immutable[frame_path]
    basis = [tuple(map(tuple, word)) for word in frame.pop('full_basis')]
    coordinates = frame['frame_coordinates']
    assert len(basis) == 59169 and len(coordinates) == 152
    assert coordinates == record['coordinates']
    prefix = record['completed_quantum_action_orbits']
    assert 10501 <= prefix < record['quantum_action_orbit_count']
    base_snapshot = record['source_snapshot_before']
    snapshot(base_snapshot, base_snapshot)
    review_path = ROOT / 'research-roadmap/unified/reviews/2026-12-11-higher-lifts/joint-frame-review.json'
    review = read(review_path)
    assert review['passed'] and review['joint_packet_sha256'] == record['frame_sha256']
    assert immutable[review_path.resolve()] == record['independent_joint_frame_review_sha256']

    prefix_review_path = args.prefix_review.resolve()
    acceleration = read(prefix_review_path, True)
    assert acceleration['status'] == 'passed_complete_fixed_prefix_acceleration_control'
    assert not acceleration['source_mismatches'] and not acceleration['full_action_mismatches']
    assert len(acceleration['rows']) == acceleration['prescribed_prefix_row_count'] == 1000
    assert acceleration['source_snapshot_before'] == base_snapshot
    snapshot(acceleration['source_snapshot_before'], acceleration['source_snapshot_after'])
    snapshot(acceleration['acceleration_snapshot_before'], acceleration['acceleration_snapshot_after'])
    control_checkpoint_path = (ROOT / acceleration['checkpoint_path']).resolve()
    control_checkpoint = read(control_checkpoint_path, True)
    assert immutable[control_checkpoint_path] == acceleration['checkpoint_sha256']
    for actual, expected in zip(acceleration['rows'], record['contraction_rows']):
        assert actual['parent'] == expected['parent']
        assert Fraction(actual['source_coefficient']) == Fraction(expected['source_coefficient'])

    del acceleration, control_checkpoint
    gc.collect()
    loading('acceleration_control_authenticated')

    native_controls = {}
    native_binary_hashes = set()
    for path, offset, count, kernel in ((args.kernel_control.resolve(), 7059, 50, True),
                                       (args.native_control.resolve(), 0, 1000, False)):
        control = read(path, True)
        assert control['status'] == 'passed_complete_native_convolution_control'
        assert control['row_offset'] == offset and control['prescribed_row_count'] == count
        assert len(control['rows']) == count
        assert not control['source_mismatches'] and not control['convolution_mismatches']
        assert not control['native_failures']
        assert control['convolution_statistics']['every_convolution_compared'] is kernel
        assert control['convolution_statistics']['packed_input_cache']['every_reuse_has_exact_content_check']
        assert len(control['boundary_controls']) == 13
        native_binary_hashes.add(control['compilation']['binary_sha256'])
        snapshot(control['source_snapshot_before'], control['source_snapshot_after'])
        reference_path = (ROOT / control['checkpoint_path']).resolve()
        reference = read(reference_path, True)
        assert immutable[reference_path] == control['checkpoint_sha256']
        assert reference['source_parameters'] == record['source_parameters']
        expected_rows = record['contraction_rows'][offset:offset + count]
        assert len(expected_rows) == count
        assert reference['contraction_rows'][offset:offset + count] == expected_rows
        for actual, expected in zip(control['rows'], expected_rows):
            assert actual['parent'] == expected['parent']
            assert Fraction(actual['source_coefficient']) == Fraction(expected['source_coefficient'])
        native_controls[str(path.relative_to(ROOT))] = immutable[path]
        del control, reference
        gc.collect()
        loading('native_control_authenticated')
    assert len(native_binary_hashes) == 1

    inventory_path, inventory_review_path = args.inventory.resolve(), args.inventory_review.resolve()
    loading('before_independent_inventory')
    inventory, inventory_review = read(inventory_path, True), read(inventory_review_path)
    loading('independent_inventory_loaded')
    assert inventory['status'] == inventory_review['status'] == 'complete_independent_structural_inventory'
    assert inventory_review['passed'] is True
    assert immutable[inventory_path] == inventory_review['packet_sha256']
    assert (ROOT / inventory_review['packet']).resolve() == inventory_path
    assert inventory['source_parameters'] == record['source_parameters']
    assert inventory['joint_frame_sha256'] == record['frame_sha256']
    assert inventory['joint_frame_review_sha256'] == record['independent_joint_frame_review_sha256']
    assert inventory['coordinates'] == coordinates
    assert inventory['source_snapshot_before'] == inventory_review['source_snapshot_before']
    snapshot(inventory['source_snapshot_before'], inventory['source_snapshot_after'])
    snapshot(inventory_review['source_snapshot_before'], inventory_review['source_snapshot_after'])
    assert inventory['coverage'] == inventory_review['coverage']
    for name, value in inventory['coverage'].items():
        if name in record:
            assert record[name] == value
    assert inventory['source_coefficients_evaluated'] is False
    assert inventory['quantum_coefficients_evaluated'] is False
    groups = inventory.pop('groups')
    assert compact_hash(groups) == record['complete_parent_transform_sha256']
    assert len(groups) == record['quantum_action_orbit_count'] == 109393
    grouped = {}
    for index, (parent, maps) in enumerate(groups):
        representative = decode_word(parent)
        assert representative not in grouped
        grouped[representative] = [(tuple(permutation), swap) for permutation, swap in maps]
        groups[index] = None
    del groups, parent, maps, representative
    assert len(grouped) == record['quantum_action_orbit_count']
    assert list(grouped) == sorted(grouped)
    assert compact_hash(list(grouped.items())) == record['complete_parent_transform_sha256']
    gc.collect()
    loading('complete_grouping_converted_and_rehashed')
    assert sum(map(len, grouped.values())) == inventory['coverage']['retained_parent_transform_count']
    assert sum(map(len, grouped.values())) + record['negative_stabilizer_parents'] + record['odd_active_trace_zero_parents'] == record['complete_inverse_parent_count']
    orbit_order = list(grouped)
    positions = {basis[index]: index for index in coordinates}

    history = record.get('continuations', [])
    assert history
    inherited_quantum_replay = 0
    for index, previous in enumerate(history):
        start, end = previous['starting_completed_orbits'], previous['completed_orbits']
        assert 0 <= start <= end <= prefix
        if index:
            assert start == history[index - 1]['completed_orbits']
        source_path = (ROOT / previous['source_path']).resolve()
        assert previous['source_sha256_before'] == previous['source_sha256_after']
        authenticate(source_path, previous['source_sha256_before'])
        historical_path = (ROOT / previous['checkpoint_path']).resolve()
        historical = read(historical_path, True)
        assert immutable[historical_path] == previous['checkpoint_sha256']
        assert historical['completed_quantum_action_orbits'] == start
        assert historical.get('continuations', []) == history[:index]
        assert historical['source_snapshot_before'] == base_snapshot
        assert historical['source_parameters'] == record['source_parameters']
        assert historical['frame_sha256'] == record['frame_sha256']
        assert record['contraction_rows'][:len(historical['contraction_rows'])] == historical['contraction_rows']
        historical_review_path = (ROOT / previous['prefix_review_path']).resolve()
        historical_review = read(historical_review_path, True)
        assert immutable[historical_review_path] == previous['prefix_review_sha256']
        snapshot(historical_review['source_snapshot_before'], historical_review['source_snapshot_after'])
        snapshot(historical_review['acceleration_snapshot_before'], historical_review['acceleration_snapshot_after'])
        for name, expected in previous.get('native_convolution_controls', {}).items():
            historical_control_path = (ROOT / name).resolve()
            historical_control = read(historical_control_path, True)
            assert immutable[historical_control_path] == expected
            snapshot(historical_control['source_snapshot_before'], historical_control['source_snapshot_after'])
            del historical_control
        for key in ('independent_inventory', 'independent_inventory_review'):
            if key + '_path' in previous:
                authenticate(ROOT / previous[key + '_path'], previous[key + '_sha256'])
                if key == 'independent_inventory_review':
                    historical_inventory_review = read(ROOT / previous[key + '_path'])
                    snapshot(historical_inventory_review['source_snapshot_before'],
                             historical_inventory_review['source_snapshot_after'])
                    del historical_inventory_review
        inherited_quantum_replay = max(inherited_quantum_replay,
                                      previous.get('saved_prefix_action_weights_verified', 0),
                                      previous.get('inherited_prefix_quantum_action_replay_orbits', 0))
        del historical, historical_review
        gc.collect()
        loading('historical_checkpoint_authenticated')
    assert history[-1]['completed_orbits'] == prefix
    assert inherited_quantum_replay >= 10501

    prefix_parents = set(orbit_order[:prefix])
    previous_parent = None
    values = Counter()
    nonzero_sources = 0
    for row in record['contraction_rows']:
        parent = decode_word(row['parent'])
        assert parent in prefix_parents
        assert previous_parent is None or previous_parent < parent
        previous_parent = parent
        weights = {index: Fraction(value) for index, value in row['weights']}
        assert len(weights) == len(row['weights']) and weights
        assert set(weights) <= set(coordinates) and all(weights.values())
        source = Fraction(row['source_coefficient'])
        if source:
            nonzero_sources += 1
            for index, value in weights.items():
                values[index] += source * value
    assert [str(values[index]) for index in coordinates] == record['values']
    assert nonzero_sources == record['nonzero_source_orbits']
    del prefix_parents, previous_parent
    gc.collect()
    loading('complete_prefix_arithmetic_verified')

    source_path = Path(__file__).resolve()
    source_hash = authenticate(source_path)
    native_target = (args.native_work.resolve() / 'so19_source_convolution.so')
    assert out not in immutable and out.with_suffix('.partial') not in immutable
    assert native_target not in immutable and native_target != out and native_target != out.with_suffix('.partial')
    children_before = resource.getrusage(resource.RUSAGE_CHILDREN)
    loading('before_native_compilation')
    library, compilation = compile_library(args.native_work.resolve())
    loading('native_compilation_complete')
    assert {compilation['binary_sha256']} == native_binary_hashes, 'Compiled binary differs from the complete accepted controls.'
    children_after = resource.getrusage(resource.RUSAGE_CHILDREN)
    compilation['compiler_child_user_seconds'] = children_after.ru_utime - children_before.ru_utime
    compilation['compiler_child_system_seconds'] = children_after.ru_stime - children_before.ru_stime
    authenticate(native_target, compilation['binary_sha256'])
    relation = CyclicDressedRelation(8, dict(pattern=(), indices=(), plus=(0, 1, 2), minus=(0, 1, 2)))
    relation.project = PfaffianCoefficient(5, 2)
    relation.pf_degree = 23
    relation.letters = 25
    convolution = CachedNativeConvolution(relation, library)
    relation.mul = convolution
    exact_source_coefficients = SourceCoefficientCache(relation)
    segment = {'checkpoint_path': str(checkpoint_path.relative_to(ROOT)),
               'checkpoint_sha256': immutable[checkpoint_path],
               'source_path': str(source_path.relative_to(ROOT)),
               'source_sha256_before': source_hash, 'starting_completed_orbits': prefix,
               'completed_orbits': prefix, 'saved_previous_processor_seconds': record['cpu_seconds'],
               'saved_previous_wall_seconds': record['wall_seconds'],
               'prefix_review_path': str(prefix_review_path.relative_to(ROOT)),
               'prefix_review_sha256': immutable[prefix_review_path],
               'native_convolution_controls': native_controls, 'native_compilation': compilation,
               'loader_memory_checkpoints': memory_checkpoints,
               'independent_inventory_path': str(inventory_path.relative_to(ROOT)),
               'independent_inventory_sha256': immutable[inventory_path],
               'independent_inventory_review_path': str(inventory_review_path.relative_to(ROOT)),
               'independent_inventory_review_sha256': immutable[inventory_review_path],
               'complete_inventory_reauthenticated': True,
               'saved_prefix_rows_authenticated': len(record['contraction_rows']),
               'saved_prefix_values_verified': True,
               'inherited_prefix_quantum_action_replay_orbits': inherited_quantum_replay,
               'saved_prefix_quantum_action_recomputed': False,
               'saved_prefix_source_coefficients_recomputed': False,
               'cache_interval': args.cache_interval,
               'prefix_scope': 'All immutable source rows and prior versions are authenticated; all 152 prefix sums are recomputed. The independent complete structural inventory is reused. No new prefix source or quantum-kernel replay is claimed.'}
    record['continuations'].append(segment)
    # Release parsed duplicate checkpoint/frame dictionaries retained only for
    # authentication; their immutable byte hashes remain checked before saves.
    loaded.clear()
    del inventory
    gc.collect()

    def save():
        for path, expected in immutable.items():
            assert sha256(path.read_bytes()).hexdigest() == expected, str(path)
        record.update(values=[str(values[index]) for index in coordinates],
                      nonzero_source_orbits=nonzero_sources,
                      cpu_seconds=time.process_time() - cpu,
                      wall_seconds=time.monotonic() - wall,
                      peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      final_coefficient_cache=exact_source_coefficients.statistics(),
                      native_convolution_statistics=convolution.statistics())
        segment.update(completed_orbits=record['completed_quantum_action_orbits'],
                       source_sha256_after=source_hash, processor_seconds=record['cpu_seconds'],
                       wall_seconds=record['wall_seconds'])
        record['processor_measurement_scope'] = 'Current continuation process, including authenticated loading, complete prefix arithmetic and new suffix evaluation. Compiler child CPU is recorded separately. Prior process measurements and versions are retained; no performance-gate claim.'
        record['memory_scope'] = 'Final coefficient caches and the content-checked packing cache have explicit entry bounds. The complete grouping, growing contraction rows and serialization buffers are also resident; no total RSS bound follows from cache entry counts.'
        temporary = out.with_suffix('.partial')
        temporary.write_bytes(gzip.compress(compact(record) + b'\n', compresslevel=1, mtime=0))
        temporary.replace(out)

    save()
    print(json.dumps({'status': 'authenticated_prefix_and_inventory', 'completed_orbits': prefix,
                      'processor_seconds': record['cpu_seconds']}), flush=True)
    for number in range(prefix, len(orbit_order)):
        if args.maximum_new_orbits is not None and number - prefix >= args.maximum_new_orbits:
            break
        pause_if_requested()
        representative = orbit_order[number]
        weights = native_weights(representative, grouped[representative], positions)
        if weights:
            source = sum((coefficient * exact_source_coefficients.coefficient(word)
                          for word, coefficient in natural_leading_terms(representative).items()), Fraction())
            record['contraction_rows'].append({'parent': representative, 'source_coefficient': str(source),
                'weights': [[index, str(value)] for index, value in sorted(weights.items())]})
            if source:
                nonzero_sources += 1
                for index, value in weights.items():
                    values[index] += source * value
        record['completed_quantum_action_orbits'] = number + 1
        if (number + 1 - prefix) % args.cache_interval == 0:
            relation.clear()
            convolution.clear_packed_inputs()
            natural_leading_terms.cache_clear()
            inverse_natural_trace.cache_clear()
            gc.collect()
        if (number + 1) % 250 == 0:
            save()
            print(json.dumps({'completed_orbits': number + 1, 'total_orbits': len(orbit_order),
                              'nonzero_sources': nonzero_sources, 'processor_seconds': record['cpu_seconds'],
                              'peak_rss_kib': record['peak_rss_kib']}), flush=True)
    if record['completed_quantum_action_orbits'] == len(orbit_order):
        complete = [Fraction()] * len(basis)
        for block in frame['blocks']:
            for coordinate, kernel in zip(block['free_coordinates'], block['kernel']):
                for index, coefficient in kernel:
                    complete[index] += values[coordinate] * Fraction(coefficient)
        assert all(complete[index] == values[index] for index in coordinates)
        record.update(status='complete_native_first_image', full_first_image=[str(value) for value in complete],
                      source_snapshot_after=base_snapshot, complete_first_image_constructed=True)
    save()
    convolution.close()
    relation.clear()
    print(json.dumps({'status': record['status'], 'completed_orbits': record['completed_quantum_action_orbits'],
                      'processor_seconds': record['cpu_seconds']}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('frame', 'checkpoint', 'prefix-review', 'kernel-control', 'native-control',
                 'inventory', 'inventory-review', 'native-work', 'out'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--cache-interval', type=int, default=128)
    parser.add_argument('--maximum-new-orbits', type=int)
    run(parser.parse_args())
