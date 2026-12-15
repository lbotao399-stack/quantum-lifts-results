"""Authenticated continuation of the native first image with bounded caches.

This does not alter the running producer. It independently reconstructs
the complete deterministic parent-transform inventory, authenticates its
hash, verifies every saved prefix action weight and accumulated value, and
then continues with the same native coefficient definitions. Only pure
memoization caches are evicted.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
import argparse
import gc
import gzip
import json
from pathlib import Path
import resource
import time

from first_image_frame import (
    HERE, compact, pause_if_requested, ordered_words, parents,
    coefficient_orbit_data, Q1d_multi, so_canon, permute_word, terminal,
    CyclicDressedRelation, PfaffianCoefficient, PHI, GHOSTS,
    natural_leading_terms,
)
from orthogonal_glueball_adjoint_replay import reconnect
from so11_algebra import inverse_natural_trace
from linear import trace_choices
from orthogonal_glueball_first_pair import _orientations
from source_acceleration import SourceCoefficientCache, native_source_action


def decode_word(word):
    return tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace)
                 for trace in word)


def native_weights(representative, transformations, positions):
    action = Counter()
    for raw, coefficient in native_source_action(representative).items():
        sign, word = so_canon(raw)
        if sign:
            action[word] += sign * coefficient
    values = Counter()
    for permutation, swap in transformations:
        for word, coefficient in action.items():
            if not coefficient:
                continue
            sign, target = permute_word(word, permutation, swap)
            if not sign:
                continue
            orientation, monomial = terminal(target)
            if orientation and monomial in positions:
                values[positions[monomial]] += sign * orientation * coefficient
    return {index: value for index, value in values.items() if value}


def run(frame_path, checkpoint_path, prefix_review_path, out, cache_interval, maximum_new_orbits):
    if not __debug__:
        raise RuntimeError('Assertions are required.')
    checkpoint_path = checkpoint_path.resolve()
    prefix_review_path = prefix_review_path.resolve()
    frame_path = frame_path.resolve()
    out = out.resolve()
    assert not out.exists(), 'Each continuation writes a new output path.'
    assert not out.with_suffix('.partial').exists(), 'Retain any previous partial output.'
    assert cache_interval > 0
    cpu, wall = time.process_time(), time.monotonic()
    frame = json.loads(gzip.decompress(frame_path.read_bytes()))
    checkpoint_bytes = checkpoint_path.read_bytes()
    checkpoint_hash = sha256(checkpoint_bytes).hexdigest()
    record = json.loads(gzip.decompress(checkpoint_bytes))
    assert frame['status'] == 'complete_exact_flavour_and_dotted_frame'
    assert record['status'] == 'complete_parent_inventory_running_native_contractions'
    assert record['frame_sha256'] == sha256(frame_path.read_bytes()).hexdigest()
    assert record['source_parameters'] == {'N': 19, 'p': 10, 'r': 5}
    basis = [tuple(map(tuple, word)) for word in frame['full_basis']]
    coordinates = frame['frame_coordinates']
    assert len(basis) == 59169 and len(coordinates) == 152
    assert coordinates == record['coordinates']
    prefix = record['completed_quantum_action_orbits']
    assert 0 < prefix < record['quantum_action_orbit_count']
    source_paths = {name: HERE.parent.parent / name
                    for name in record['source_snapshot_before']}
    before = {name: sha256(path.read_bytes()).hexdigest()
              for name, path in source_paths.items()}
    assert before == record['source_snapshot_before']
    continuation_hash = sha256(Path(__file__).read_bytes()).hexdigest()
    review_path = HERE.parent.parent / 'research-roadmap/unified/reviews/2026-12-11-higher-lifts/joint-frame-review.json'
    review = json.loads(review_path.read_text())
    assert review['passed'] is True
    assert review['joint_packet_sha256'] == record['frame_sha256']
    assert sha256(review_path.read_bytes()).hexdigest() == record['independent_joint_frame_review_sha256']

    prefix_review_bytes = prefix_review_path.read_bytes()
    prefix_review_hash = sha256(prefix_review_bytes).hexdigest()
    prefix_review = json.loads(gzip.decompress(prefix_review_bytes))
    assert prefix_review['status'] == 'passed_complete_fixed_prefix_acceleration_control'
    assert not prefix_review['source_mismatches'] and not prefix_review['full_action_mismatches']
    assert len(prefix_review['rows']) == prefix_review['prescribed_prefix_row_count']
    assert prefix_review['source_snapshot_before'] == before == prefix_review['source_snapshot_after']
    assert prefix_review['acceleration_snapshot_before'] == prefix_review['acceleration_snapshot_after']
    for name, expected in prefix_review['acceleration_snapshot_before'].items():
        assert sha256((HERE.parent.parent / name).read_bytes()).hexdigest() == expected
    control_checkpoint = HERE.parent.parent / prefix_review['checkpoint_path']
    assert sha256(control_checkpoint.read_bytes()).hexdigest() == prefix_review['checkpoint_sha256']
    assert len(record['contraction_rows']) >= len(prefix_review['rows'])
    for actual, expected in zip(prefix_review['rows'], record['contraction_rows']):
        assert actual['parent'] == expected['parent']
        assert Fraction(actual['source_coefficient']) == Fraction(expected['source_coefficient'])

    history = record.get('continuations', [])
    protected_paths = {checkpoint_path, prefix_review_path, frame_path,
                       review_path.resolve(), control_checkpoint.resolve(),
                       Path(__file__).resolve()}
    protected_paths.update(path.resolve() for path in source_paths.values())
    protected_paths.update((HERE.parent.parent / name).resolve()
                           for name in prefix_review['acceleration_snapshot_before'])
    for index, previous in enumerate(history):
        start = previous['starting_completed_orbits']
        end = previous['completed_orbits']
        assert 0 <= start <= end <= prefix
        if index:
            assert start == history[index - 1]['completed_orbits']
        assert previous['source_sha256_before'] == previous['source_sha256_after']
        assert sha256((HERE.parent.parent / previous['source_path']).read_bytes()).hexdigest() == previous['source_sha256_before']
        historical_checkpoint = (HERE.parent.parent / previous['checkpoint_path']).resolve()
        historical_bytes = historical_checkpoint.read_bytes()
        assert sha256(historical_bytes).hexdigest() == previous['checkpoint_sha256']
        historical_record = json.loads(gzip.decompress(historical_bytes))
        assert historical_record['completed_quantum_action_orbits'] == start
        assert historical_record.get('continuations', []) == history[:index]
        assert historical_record['source_parameters'] == record['source_parameters']
        assert historical_record['frame_sha256'] == record['frame_sha256']
        assert historical_record['source_snapshot_before'] == before
        historical_review = (HERE.parent.parent / previous['prefix_review_path']).resolve()
        assert sha256(historical_review.read_bytes()).hexdigest() == previous['prefix_review_sha256']
        protected_paths.update((historical_checkpoint, historical_review,
                                (HERE.parent.parent / previous['source_path']).resolve()))
    if history:
        assert history[-1]['completed_orbits'] == prefix
    assert out not in protected_paths
    assert out.with_suffix('.partial') not in protected_paths

    segment = {'checkpoint_path': str(checkpoint_path.relative_to(HERE.parent.parent)),
               'checkpoint_sha256': checkpoint_hash,
               'source_path': str(Path(__file__).resolve().relative_to(HERE.parent.parent)),
               'starting_completed_orbits': prefix,
               'completed_orbits': prefix,
               'saved_previous_processor_seconds': record['cpu_seconds'],
               'saved_previous_wall_seconds': record['wall_seconds'],
               'source_sha256_before': continuation_hash,
               'prefix_review_path': str(prefix_review_path.relative_to(HERE.parent.parent)),
               'prefix_review_sha256': prefix_review_hash,
               'replayed_source_coefficient_prefix_rows': len(prefix_review['rows']),
               'cache_interval': cache_interval,
               'previous_uncheckpointed_work': 'Not represented as completed work. Preserve the prior process log separately; no performance claim is made.'}
    record.setdefault('continuations', []).append(segment)

    ordered = ordered_words(basis, coordinates)
    assert len(ordered) == record['ordered_representative_count']
    incoming = set()
    for number, word in enumerate(ordered):
        pause_if_requested()
        incoming.update(parents((word,), active_even=False))
        if number % 80 == 0:
            print(json.dumps({'stage': 'reconstructing_raw_parents',
                              'target_representatives': number + 1,
                              'raw_parents': len(incoming)}), flush=True)
    incoming = sorted(incoming)
    assert len(incoming) == record['complete_inverse_parent_count']
    assert sha256(compact(incoming)).hexdigest() == record['complete_inverse_parent_sha256']
    reconnect.cache_clear()
    trace_choices.cache_clear()
    _orientations.cache_clear()
    del ordered
    gc.collect()

    grouped = defaultdict(list)
    homotopy_zero = forced_zero = 0
    for number, parent in enumerate(incoming):
        if number % 1000 == 0:
            pause_if_requested()
        active = [(trace, letter) for trace in parent for letter in trace
                  if letter[0] + letter[1] + len(letter[2]) == 2]
        assert len(active) == 1
        if len(active[0][0]) % 2:
            homotopy_zero += 1
            continue
        representative, sign, permutation, swap = coefficient_orbit_data(parent)
        if not sign:
            forced_zero += 1
        else:
            inverse = tuple(permutation.index(i) for i in range(3))
            grouped[representative].append((inverse, swap))
        if number % 10000 == 0:
            print(json.dumps({'stage': 'reconstructing_transformations',
                              'parents': number + 1}), flush=True)
    assert homotopy_zero == record['odd_active_trace_zero_parents']
    assert forced_zero == record['negative_stabilizer_parents']
    assert sum(map(len, grouped.values())) + homotopy_zero + forced_zero == len(incoming)
    assert len(grouped) == record['quantum_action_orbit_count']
    assert sha256(compact(sorted(grouped.items()))).hexdigest() == record['complete_parent_transform_sha256']
    del incoming
    gc.collect()
    orbit_order = sorted(grouped)
    positions = {basis[index]: index for index in coordinates}

    saved_rows = {decode_word(row['parent']): row for row in record['contraction_rows']}
    assert len(saved_rows) == len(record['contraction_rows'])
    assert list(saved_rows) == sorted(saved_rows)
    assert set(saved_rows) <= set(orbit_order[:prefix])
    values = Counter()
    nonzero_sources = 0
    for number, representative in enumerate(orbit_order[:prefix]):
        pause_if_requested()
        actual = native_weights(representative, grouped[representative], positions)
        if not actual:
            assert representative not in saved_rows
            continue
        row = saved_rows[representative]
        expected = {index: Fraction(value) for index, value in row['weights']}
        assert actual == expected
        source = Fraction(row['source_coefficient'])
        if source:
            nonzero_sources += 1
            for index, value in actual.items():
                values[index] += source * value
        if number % 250 == 0:
            print(json.dumps({'stage': 'verifying_saved_prefix',
                              'orbits': number + 1}), flush=True)
    assert [str(values[index]) for index in coordinates] == record['values']
    assert nonzero_sources == record['nonzero_source_orbits']
    segment.update(complete_inventory_reauthenticated=True,
                   saved_prefix_action_weights_verified=prefix,
                   saved_prefix_values_verified=True)
    del saved_rows
    gc.collect()

    relation = CyclicDressedRelation(8, dict(pattern=(), indices=(),
                                            plus=(0, 1, 2), minus=(0, 1, 2)))
    relation.project = PfaffianCoefficient(5, 2)
    relation.pf_degree = 23
    relation.letters = 25

    exact_source_coefficients = SourceCoefficientCache(relation)

    def save():
        assert sha256(checkpoint_path.read_bytes()).hexdigest() == checkpoint_hash
        assert sha256(prefix_review_path.read_bytes()).hexdigest() == prefix_review_hash
        assert sha256(control_checkpoint.read_bytes()).hexdigest() == prefix_review['checkpoint_sha256']
        assert sha256(Path(__file__).read_bytes()).hexdigest() == continuation_hash
        assert {name: sha256(path.read_bytes()).hexdigest()
                for name, path in source_paths.items()} == before
        for name, expected in prefix_review['acceleration_snapshot_before'].items():
            assert sha256((HERE.parent.parent / name).read_bytes()).hexdigest() == expected
        current_cpu = time.process_time() - cpu
        record.update(values=[str(values[index]) for index in coordinates],
                      nonzero_source_orbits=nonzero_sources,
                      cpu_seconds=current_cpu,
                      wall_seconds=time.monotonic() - wall,
                      peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        record['final_coefficient_cache'] = exact_source_coefficients.statistics()
        record['memory_scope'] = 'Memoization entry counts and eviction intervals are bounded. The complete grouped map, accumulating contraction rows, and serialization buffers remain resident; this is not a proof of a total RSS bound.'
        segment.update(completed_orbits=record['completed_quantum_action_orbits'],
                       source_sha256_after=continuation_hash,
                       processor_seconds=current_cpu,
                       wall_seconds=record['wall_seconds'])
        record['processor_measurement_scope'] = 'The current continuation process, including complete inventory reconstruction and exact prefix verification. Each previous saved process measurement remains in continuations; uncheckpointed prior work is not reclassified as completed work. No performance claim.'
        temporary = out.with_suffix('.partial')
        temporary.write_bytes(gzip.compress(compact(record) + b'\n', compresslevel=1, mtime=0))
        temporary.replace(out)

    save()
    for number in range(prefix, len(orbit_order)):
        if maximum_new_orbits is not None and number - prefix >= maximum_new_orbits:
            break
        pause_if_requested()
        representative = orbit_order[number]
        weights = native_weights(representative, grouped[representative], positions)
        if weights:
            source = Fraction()
            for word, coefficient in natural_leading_terms(representative).items():
                source += coefficient * exact_source_coefficients.coefficient(word)
            record['contraction_rows'].append(
                {'parent': representative, 'source_coefficient': str(source),
                 'weights': [[index, str(value)] for index, value in sorted(weights.items())]})
            if source:
                nonzero_sources += 1
                for index, value in weights.items():
                    values[index] += source * value
        record['completed_quantum_action_orbits'] = number + 1
        if (number + 1 - prefix) % cache_interval == 0:
            relation.clear()
            natural_leading_terms.cache_clear()
            inverse_natural_trace.cache_clear()
            gc.collect()
        if (number + 1) % 250 == 0:
            save()
            print(json.dumps({'completed_orbits': number + 1,
                              'total_orbits': len(orbit_order),
                              'nonzero_sources': nonzero_sources,
                              'continuation_processor_seconds': record['cpu_seconds'],
                              'peak_rss_kib': record['peak_rss_kib']}), flush=True)
    relation.clear()
    natural_leading_terms.cache_clear()
    inverse_natural_trace.cache_clear()
    after = {name: sha256(path.read_bytes()).hexdigest()
             for name, path in source_paths.items()}
    assert before == after
    assert continuation_hash == sha256(Path(__file__).read_bytes()).hexdigest()
    segment['source_sha256_after'] = continuation_hash
    if record['completed_quantum_action_orbits'] == len(orbit_order):
        complete = [Fraction()] * len(basis)
        for block in frame['blocks']:
            for coordinate, kernel in zip(block['free_coordinates'], block['kernel']):
                for index, coefficient in kernel:
                    complete[index] += values[coordinate] * Fraction(coefficient)
        assert all(complete[index] == values[index] for index in coordinates)
        record.update(status='complete_native_first_image',
                      full_first_image=[str(value) for value in complete],
                      source_snapshot_after=after,
                      complete_first_image_constructed=True)
    save()
    print(json.dumps({'status': record['status'],
                      'completed_orbits': record['completed_quantum_action_orbits'],
                      'continuation_processor_seconds': record['cpu_seconds']}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--frame', type=Path, required=True)
    parser.add_argument('--checkpoint', type=Path, required=True)
    parser.add_argument('--prefix-review', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--cache-interval', type=int, default=128)
    parser.add_argument('--maximum-new-orbits', type=int)
    args = parser.parse_args()
    run(args.frame, args.checkpoint, args.prefix_review, args.out, args.cache_interval, args.maximum_new_orbits)
