"""Complete native SO19 first image on an exact injective invariant frame.

Every inverse Fierz parent is retained. The twelve scalar/dotted renamings
only share repeated evaluations; each original parent contribution is
restored. No averaged operator is constructed or applied to a cochain.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
import argparse
import gzip
import json
from pathlib import Path
import resource
import sys
import time

from relations import HERE
from cyclic_relations import CyclicDressedRelation
from orthogonal_glueball_first_pair import PfaffianCoefficient, PHI, GHOSTS
from orthogonal_glueball_adjoint_replay import parents
from rank_four_lowered_replay import Q1d_multi, terminal
from mixed_incoming import so_canon
from linear import ordered_words
sys.path.insert(0, str(HERE.parent / 'native_solver_20261204'))
from so11_algebra import natural_leading_terms, coefficient_orbit_data, permute_word


def compact(value):
    return json.dumps(value, separators=(',', ':')).encode()


def pause_if_requested():
    path = Path('/tmp/quantum-lifts-higher.pause')
    if path.exists():
        print(json.dumps({'status': 'paused_for_isolated_trial'}), flush=True)
        while path.exists():
            time.sleep(0.5)
        print(json.dumps({'status': 'resumed_native_calculation'}), flush=True)


def run(frame_path, out, inventory_only=False):
    cpu, wall = time.process_time(), time.monotonic()
    frame = json.loads(gzip.decompress(frame_path.read_bytes()))
    assert frame['status'] == 'complete_exact_flavour_and_dotted_frame'
    basis = [tuple(map(tuple, word)) for word in frame['full_basis']]
    coordinates = frame['frame_coordinates']
    assert frame['native_weight_dotted_first'] == [6, 6, 4, 4, 4]
    assert len(basis) == 59169 and len(coordinates) == 152
    review_path = HERE.parent.parent / 'research-roadmap/unified/reviews/2026-12-11-higher-lifts/joint-frame-review.json'
    review = json.loads(review_path.read_text())
    assert review['passed'] is True
    assert review['joint_packet_sha256'] == sha256(frame_path.read_bytes()).hexdigest()
    assert review['complete_ordered_coordinates'] == 59169
    assert review['joint_kernel_dimension'] == 152
    source_paths = [Path(__file__), HERE / 'relations.py',
                    HERE.parent / 'structural_reduction_20261204/cyclic_relations.py',
                    HERE.parent / 'structural_reduction_20261204/dressed_relations.py',
                    HERE.parent / 'structural_reduction_20261204/linear.py',
                    HERE.parent / 'native_solver_20261204/so11_algebra.py']
    source_paths.extend(Path(sys.modules[function.__module__].__file__).resolve()
                        for function in (parents, Q1d_multi, terminal, so_canon,
                                         PfaffianCoefficient, coefficient_orbit_data))
    source_paths.append(Path(sys.modules['orthogonal_glueball_second_pair'].__file__).resolve())
    source_paths = sorted(set(path.resolve() for path in source_paths))
    source_hashes = {str(path.relative_to(HERE.parent.parent)): sha256(path.read_bytes()).hexdigest()
                     for path in source_paths}
    record = {'status': 'building_complete_native_parent_inventory',
              'source_parameters': {'N': 19, 'p': 10, 'r': 5},
              'frame_file': frame_path.name,
              'frame_sha256': sha256(frame_path.read_bytes()).hexdigest(),
              'independent_joint_frame_review_sha256': sha256(review_path.read_bytes()).hexdigest(),
              'full_ordered_dimension': len(basis), 'coordinates': coordinates,
              'source_snapshot_before': source_hashes,
              'higher_differential_decision': False, 'contraction_rows': []}

    def save():
        record.update(cpu_seconds=time.process_time() - cpu,
                      wall_seconds=time.monotonic() - wall,
                      peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        temporary = out.with_suffix('.partial')
        temporary.write_bytes(gzip.compress(compact(record) + b'\n', mtime=0))
        temporary.replace(out)

    save()
    ordered = ordered_words(basis, coordinates)
    record['ordered_representative_count'] = len(ordered)
    save()
    print(json.dumps({'ordered_representatives': len(ordered),
                      'cpu_seconds': time.process_time() - cpu}), flush=True)
    incoming = set()
    for number, word in enumerate(ordered):
        pause_if_requested()
        incoming.update(parents((word,), active_even=False))
        if number % 40 == 0:
            print(json.dumps({'target_representatives_processed': number + 1,
                              'raw_inverse_parents_so_far': len(incoming),
                              'cpu_seconds': time.process_time() - cpu}), flush=True)
    incoming = sorted(incoming)
    record.update(ordered_representative_count=len(ordered),
                  complete_inverse_parent_count=len(incoming),
                  complete_inverse_parent_sha256=sha256(compact(incoming)).hexdigest())
    print(json.dumps({'frame_coordinates': len(coordinates),
                      'ordered_representatives': len(ordered),
                      'complete_inverse_parents': len(incoming)}), flush=True)
    save()
    if inventory_only:
        record['status'] = 'complete_native_parent_inventory_only'
        save()
        return record

    grouped = defaultdict(list)
    forced_zero = 0
    homotopy_zero = 0
    for number, parent in enumerate(incoming):
        if number % 1000 == 0:
            pause_if_requested()
        active = [(trace, letter) for trace in parent for letter in trace
                  if letter[0] + letter[1] + len(letter[2]) == 2]
        assert len(active) == 1
        # The natural primitive shortens an odd trace to an even trace.
        # An odd trace containing the unique second jet has exactly zero
        # source coefficient. It remains counted in the full inventory.
        if len(active[0][0]) % 2:
            homotopy_zero += 1
            continue
        # Degree-five determinant characters have the same signs as the
        # degree-three characters of this public routine: both are odd.
        representative, sign, permutation, swap = coefficient_orbit_data(parent)
        if not sign:
            forced_zero += 1
        else:
            inverse = tuple(permutation.index(i) for i in range(3))
            grouped[representative].append((inverse, swap))
        if number % 10000 == 0:
            print(json.dumps({'grouped_parents': number + 1,
                              'cpu_seconds': time.process_time() - cpu}), flush=True)
    assert sum(map(len, grouped.values())) + forced_zero + homotopy_zero == len(incoming)
    record.update(negative_stabilizer_parents=forced_zero,
                  odd_active_trace_zero_parents=homotopy_zero,
                  quantum_action_orbit_count=len(grouped),
                  complete_parent_transform_sha256=sha256(compact(sorted(grouped.items()))).hexdigest(),
                  source_permutation_characters={'scalar_determinant_degree': 5,
                                                 'dotted_determinant_degree': 5},
                  quantum_character='det(scalar permutation) times det(dotted exchange); multiplying the degree-five source character leaves character one.',
                  status='complete_parent_inventory_running_native_contractions')
    positions = {basis[index]: index for index in coordinates}
    relation = CyclicDressedRelation(8, dict(pattern=(), indices=(),
                                            plus=(0, 1, 2), minus=(0, 1, 2)))
    relation.project = PfaffianCoefficient(5, 2)
    relation.pf_degree = 23
    relation.letters = 25
    values = Counter()
    nonzero_sources = 0
    for number, representative in enumerate(sorted(grouped)):
        pause_if_requested()
        action = Counter()
        for raw, coefficient in Q1d_multi(representative, 19, 'SO_odd').items():
            sign, word = so_canon(raw)
            if sign:
                action[word] += sign * coefficient
        weights = Counter()
        for permutation, swap in grouped[representative]:
            for word, coefficient in action.items():
                if not coefficient:
                    continue
                sign, target = permute_word(word, permutation, swap)
                if not sign:
                    continue
                orientation, monomial = terminal(target)
                if orientation and monomial in positions:
                    weights[positions[monomial]] += sign * orientation * coefficient
        weights = {index: value for index, value in weights.items() if value}
        if weights:
            source = Fraction()
            for word, coefficient in natural_leading_terms(representative).items():
                encoded = tuple(tuple((PHI + GHOSTS).index(letter) for letter in trace)
                                for trace in word)
                source += coefficient * relation.coefficient(encoded)
            record['contraction_rows'].append(
                {'parent': representative, 'source_coefficient': str(source),
                 'weights': [[index, str(value)] for index, value in sorted(weights.items())]})
            if source:
                nonzero_sources += 1
                for index, value in weights.items():
                    values[index] += source * value
        if number % 100 == 0:
            record.update(completed_quantum_action_orbits=number + 1,
                          values=[str(values[index]) for index in coordinates],
                          nonzero_source_orbits=nonzero_sources)
            if number % 500 == 0:
                save()
            print(json.dumps({'completed_orbits': number + 1,
                              'total_orbits': len(grouped),
                              'nonzero_sources': nonzero_sources,
                              'cpu_seconds': time.process_time() - cpu}), flush=True)
    relation.clear()
    complete = [Fraction()] * len(basis)
    for block in frame['blocks']:
        for coordinate, kernel in zip(block['free_coordinates'], block['kernel']):
            for index, coefficient in kernel:
                complete[index] += values[coordinate] * Fraction(coefficient)
    assert all(complete[index] == values[index] for index in coordinates)
    after = {str(path.relative_to(HERE.parent.parent)): sha256(path.read_bytes()).hexdigest()
             for path in source_paths}
    assert source_hashes == after, 'A source file changed during the full native calculation.'
    record.update(status='complete_native_first_image',
                  values=[str(values[index]) for index in coordinates],
                  full_first_image=[str(value) for value in complete],
                  nonzero_source_orbits=nonzero_sources,
                  completed_quantum_action_orbits=len(grouped),
                  source_snapshot_after=after,
                  complete_first_image_constructed=True)
    save()
    print(json.dumps({'status': record['status'],
                      'nonzero_full_coordinates': sum(bool(value) for value in complete),
                      'cpu_seconds': record['cpu_seconds']}), flush=True)
    return record


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--frame', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--inventory-only', action='store_true')
    args = parser.parse_args()
    run(args.frame, args.out, args.inventory_only)
