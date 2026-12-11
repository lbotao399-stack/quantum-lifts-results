"""Complete native contributions on one declared half-open parent-orbit interval.

The entire independent grouping is authenticated before the interval is kept.
An interval output never claims a complete first image. The full image requires
an authenticated union of all intervals, exact overlap checks and reconstruction.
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

from first_image_frame import HERE, compact, CyclicDressedRelation, PfaffianCoefficient, natural_leading_terms
from resume_first_image import decode_word, native_weights
from so11_algebra import inverse_natural_trace
from source_acceleration import SourceCoefficientCache
from source_convolution_native import compile_library
from source_convolution_cached import CachedNativeConvolution

ROOT = HERE.parent.parent
WEIGHTS_SOURCE_HASH = 'd4339c4c442bed62a75eb7e7fb9ecbafa5c60362e2f516989d9567dddc845bb9'


def compact_hash(value):
    result = sha256()
    for piece in json.JSONEncoder(separators=(',', ':')).iterencode(value):
        result.update(piece.encode())
    return result.hexdigest()


def run(args):
    assert __debug__
    assert 0 <= args.start < args.end <= 109393
    assert args.cache_interval > 0
    out = args.out.resolve()
    assert not out.exists() and not out.with_suffix('.partial').exists()
    cpu, wall = time.process_time(), time.monotonic()
    immutable = {}
    source_snapshot = {}
    memory_checkpoints = []

    def progress(stage, **values):
        value = {'stage': stage, **values, 'processor_seconds': time.process_time() - cpu,
                 'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
        memory_checkpoints.append(value)
        print(json.dumps(value), flush=True)

    def authenticate(path, expected=None):
        path = Path(path).resolve()
        result = sha256(path.read_bytes()).hexdigest()
        assert expected is None or result == expected, str(path)
        assert path not in immutable or immutable[path] == result
        immutable[path] = result
        return result

    def read(path, compressed=False):
        path = Path(path).resolve()
        data = path.read_bytes()
        result = sha256(data).hexdigest()
        assert path not in immutable or immutable[path] == result
        immutable[path] = result
        return json.loads(gzip.decompress(data) if compressed else data)

    def snapshot(before, after):
        assert before == after
        for name, expected in before.items():
            authenticate(ROOT / name, expected)
            assert name not in source_snapshot or source_snapshot[name] == expected
            source_snapshot[name] = expected

    worker_source = Path(__file__).resolve()
    worker_hash = authenticate(worker_source)
    source_snapshot[str(worker_source.relative_to(ROOT))] = worker_hash
    helper = HERE / 'resume_first_image.py'
    authenticate(helper, WEIGHTS_SOURCE_HASH)
    source_snapshot[str(helper.relative_to(ROOT))] = WEIGHTS_SOURCE_HASH
    progress('before_frame')
    frame_path = args.frame.resolve()
    frame = read(frame_path, True)
    assert frame['status'] == 'complete_exact_flavour_and_dotted_frame'
    assert frame['native_weight_dotted_first'] == [6, 6, 4, 4, 4]
    assert len(frame['full_basis']) == 59169
    coordinates = frame['frame_coordinates']
    assert len(coordinates) == len(set(coordinates)) == 152
    positions = {tuple(map(tuple, frame['full_basis'][index])): index for index in coordinates}
    assert len(positions) == 152
    frame_hash = immutable[frame_path]
    del frame
    gc.collect()
    progress('complete_frame_authenticated')

    acceleration_path = args.prefix_review.resolve()
    acceleration = read(acceleration_path, True)
    assert acceleration['status'] == 'passed_complete_fixed_prefix_acceleration_control'
    assert not acceleration['source_mismatches'] and not acceleration['full_action_mismatches']
    assert len(acceleration['rows']) == acceleration['prescribed_prefix_row_count'] == 1000
    snapshot(acceleration['source_snapshot_before'], acceleration['source_snapshot_after'])
    snapshot(acceleration['acceleration_snapshot_before'], acceleration['acceleration_snapshot_after'])
    authenticate(ROOT / acceleration['checkpoint_path'], acceleration['checkpoint_sha256'])
    del acceleration
    controls, binary_hashes = {}, set()
    for path, offset, count, complete_kernel in ((args.kernel_control.resolve(), 7059, 50, True),
                                                 (args.native_control.resolve(), 0, 1000, False)):
        control = read(path, True)
        assert control['status'] == 'passed_complete_native_convolution_control'
        assert control['row_offset'] == offset and control['prescribed_row_count'] == count
        assert len(control['rows']) == count and len(control['boundary_controls']) == 13
        assert not control['source_mismatches'] and not control['convolution_mismatches'] and not control['native_failures']
        assert control['convolution_statistics']['every_convolution_compared'] is complete_kernel
        assert control['convolution_statistics']['packed_input_cache']['every_reuse_has_exact_content_check']
        snapshot(control['source_snapshot_before'], control['source_snapshot_after'])
        authenticate(ROOT / control['checkpoint_path'], control['checkpoint_sha256'])
        controls[str(path.relative_to(ROOT))] = immutable[path]
        binary_hashes.add(control['compilation']['binary_sha256'])
        del control
    assert len(binary_hashes) == 1
    gc.collect()
    progress('native_controls_authenticated')

    inventory_path, review_path = args.inventory.resolve(), args.inventory_review.resolve()
    review = read(review_path)
    assert review['passed'] and review['status'] == 'complete_independent_structural_inventory'
    assert (ROOT / review['packet']).resolve() == inventory_path
    snapshot(review['source_snapshot_before'], review['source_snapshot_after'])
    inventory = read(inventory_path, True)
    assert immutable[inventory_path] == review['packet_sha256']
    assert inventory['status'] == 'complete_independent_structural_inventory'
    assert inventory['source_parameters'] == {'N': 19, 'p': 10, 'r': 5}
    assert inventory['joint_frame_sha256'] == frame_hash and inventory['coordinates'] == coordinates
    assert inventory['coverage'] == review['coverage']
    assert inventory['source_snapshot_before'] == review['source_snapshot_before']
    snapshot(inventory['source_snapshot_before'], inventory['source_snapshot_after'])
    coverage = inventory['coverage']
    assert coverage['quantum_action_orbit_count'] == 109393
    assert coverage['complete_inverse_parent_count'] == 268443
    assert coverage['negative_stabilizer_parents'] == 9 and coverage['odd_active_trace_zero_parents'] == 0
    groups = inventory.pop('groups')
    assert len(groups) == coverage['quantum_action_orbit_count']
    assert compact_hash(groups) == coverage['complete_parent_transform_sha256']
    interval_hash = compact_hash(groups[args.start:args.end])
    local = []
    for index, (parent, maps) in enumerate(groups):
        if args.start <= index < args.end:
            local.append((decode_word(parent), [(tuple(permutation), swap) for permutation, swap in maps]))
        groups[index] = None
    del groups, parent, maps, inventory, review
    assert len(local) == args.end - args.start
    assert all(local[index - 1][0] < local[index][0] for index in range(1, len(local)))
    assert compact_hash(local) == interval_hash
    gc.collect()
    progress('complete_inventory_and_interval_authenticated', interval_start=args.start, interval_end=args.end)

    native_target = args.native_work.resolve() / 'so19_source_convolution.so'
    assert out not in immutable and out.with_suffix('.partial') not in immutable
    assert native_target not in immutable and native_target not in (out, out.with_suffix('.partial'))
    children_before = resource.getrusage(resource.RUSAGE_CHILDREN)
    library, compilation = compile_library(args.native_work.resolve())
    children_after = resource.getrusage(resource.RUSAGE_CHILDREN)
    compilation['compiler_child_user_seconds'] = children_after.ru_utime - children_before.ru_utime
    compilation['compiler_child_system_seconds'] = children_after.ru_stime - children_before.ru_stime
    assert {compilation['binary_sha256']} == binary_hashes
    authenticate(native_target, compilation['binary_sha256'])
    relation = CyclicDressedRelation(8, dict(pattern=(), indices=(), plus=(0, 1, 2), minus=(0, 1, 2)))
    relation.project = PfaffianCoefficient(5, 2)
    relation.pf_degree = 23
    relation.letters = 25
    convolution = CachedNativeConvolution(relation, library)
    relation.mul = convolution
    coefficients = SourceCoefficientCache(relation)
    values = Counter()
    record = {'schema': 'complete-native-so19-parent-orbit-interval-v1', 'status': 'running_native_interval',
              'source_parameters': {'N': 19, 'p': 10, 'r': 5}, 'frame_sha256': frame_hash,
              'coordinates': coordinates, 'full_ordered_dimension': 59169,
              'interval_start': args.start, 'interval_stop': args.end, 'next_orbit_index': args.start,
              'processed_orbit_count': 0,
              'interval_group_sha256': interval_hash, 'interval_parent_transform_count': sum(len(maps) for _, maps in local),
              'independent_inventory_path': str(inventory_path.relative_to(ROOT)),
              'independent_inventory_sha256': immutable[inventory_path],
              'independent_inventory_review_path': str(review_path.relative_to(ROOT)),
              'independent_inventory_review_sha256': immutable[review_path], 'complete_inventory_coverage': coverage,
              'prefix_review_path': str(acceleration_path.relative_to(ROOT)), 'prefix_review_sha256': immutable[acceleration_path],
              'native_convolution_controls': controls, 'native_compilation': compilation,
              'source_snapshot_before': source_snapshot, 'worker_source_path': str(worker_source.relative_to(ROOT)),
              'worker_source_sha256': worker_hash, 'contraction_rows': [], 'zero_action_orbit_indices': [],
              'nonzero_source_orbits': 0,
              'zero_quantum_action_orbits': 0, 'zero_source_query_rows': 0,
              'loader_memory_checkpoints': memory_checkpoints, 'cache_interval': args.cache_interval,
              'full_first_image_decision': False, 'complete_first_image_constructed': False,
              'higher_differential_decision': False, 'performance_gate_claim': False,
              'scope': 'Every native contribution in the declared half-open interval is retained. This is an interval sum only; complete coverage, overlap equality and the complete image reconstruction are separate obligations.'}

    def save():
        for path, expected in immutable.items():
            assert sha256(path.read_bytes()).hexdigest() == expected, str(path)
        assert record['processed_orbit_count'] == record['next_orbit_index'] - args.start
        query_indices = [row['orbit_index'] for row in record['contraction_rows']]
        assert sorted(query_indices + record['zero_action_orbit_indices']) == list(range(args.start, record['next_orbit_index']))
        assert record['zero_quantum_action_orbits'] == len(record['zero_action_orbit_indices'])
        assert record['nonzero_source_orbits'] + record['zero_source_query_rows'] == len(query_indices)
        record.update(values=[str(values[index]) for index in coordinates],
                      source_snapshot_after=source_snapshot,
                      processor_seconds=time.process_time() - cpu, wall_seconds=time.monotonic() - wall,
                      peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      final_coefficient_cache=coefficients.statistics(), native_convolution_statistics=convolution.statistics())
        temporary = out.with_suffix('.partial')
        temporary.write_bytes(gzip.compress(compact(record) + b'\n', compresslevel=1, mtime=0))
        temporary.replace(out)

    save()
    for index, (parent, maps) in enumerate(local, args.start):
        weights = native_weights(parent, maps, positions)
        if weights:
            source = sum((factor * coefficients.coefficient(word)
                          for word, factor in natural_leading_terms(parent).items()), Fraction())
            record['contraction_rows'].append({'orbit_index': index, 'parent': parent, 'source_coefficient': str(source),
                'weights': [[coordinate, str(value)] for coordinate, value in sorted(weights.items())]})
            if source:
                record['nonzero_source_orbits'] += 1
                for coordinate, value in weights.items():
                    values[coordinate] += source * value
            else:
                record['zero_source_query_rows'] += 1
        else:
            record['zero_quantum_action_orbits'] += 1
            record['zero_action_orbit_indices'].append(index)
        record['next_orbit_index'] = index + 1
        record['processed_orbit_count'] = index + 1 - args.start
        if (index + 1 - args.start) % args.cache_interval == 0:
            relation.clear()
            convolution.clear_packed_inputs()
            natural_leading_terms.cache_clear()
            inverse_natural_trace.cache_clear()
            gc.collect()
        if (index + 1 - args.start) % 250 == 0:
            save()
            print(json.dumps({'next_orbit_index': index + 1, 'interval_stop': args.end,
                              'processor_seconds': record['processor_seconds'], 'peak_rss_kib': record['peak_rss_kib']}), flush=True)
    assert record['next_orbit_index'] == args.end
    assert len(record['contraction_rows']) + record['zero_quantum_action_orbits'] == args.end - args.start
    record['status'] = 'complete_native_interval'
    save()
    convolution.close()
    relation.clear()
    print(json.dumps({'status': record['status'], 'interval_start': args.start, 'interval_stop': args.end,
                      'processor_seconds': record['processor_seconds'], 'peak_rss_kib': record['peak_rss_kib']}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('frame', 'prefix-review', 'kernel-control', 'native-control', 'inventory',
                 'inventory-review', 'native-work', 'out'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--start', type=int, required=True)
    parser.add_argument('--end', type=int, required=True)
    parser.add_argument('--cache-interval', type=int, default=128)
    run(parser.parse_args())
