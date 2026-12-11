"""Replay every relation entry through the original literal trace-log DP.

No determinant-transfer evaluator is imported. The generated native path
recipes and every ordinary coordinate of the authenticated 211-frame are
evaluated directly; every mismatch is retained.
"""
from fractions import Fraction
from hashlib import sha256
import argparse
import gzip
import json
from pathlib import Path
import resource
import sys
import time

from relations import HERE, HigherScalarRelation, specifications


def compact(value):
    return json.dumps(value, separators=(',', ':')).encode()


def pause_if_requested():
    path = Path('/tmp/quantum-lifts-higher.pause')
    if path.exists():
        print(json.dumps({'status': 'paused_for_isolated_trial'}), flush=True)
        while path.exists():
            time.sleep(0.5)
        print(json.dumps({'status': 'resumed_literal_replay'}), flush=True)


def run(frame_path, optimized_path, out):
    cpu, wall = time.process_time(), time.monotonic()
    frame = json.loads(gzip.decompress(frame_path.read_bytes()))
    optimized = json.loads(gzip.decompress(optimized_path.read_bytes()))
    assert frame['status'] == 'complete_exact_flavour_frame'
    assert optimized['status'] == 'complete_exact_ordered_relation_image'
    assert optimized['frame_sha256'] == sha256(frame_path.read_bytes()).hexdigest()
    assert optimized['coordinates'] == frame['frame_coordinates']
    assert len(optimized['rows']) == 56
    assert len(frame['full_basis']) == 59169
    assert len(frame['frame_coordinates']) == 211
    assert all(len(row['coefficients']) == 211 for row in optimized['rows'])
    review_path = HERE.parent.parent / 'research-roadmap/unified/reviews/2026-12-11-higher-lifts/flavour-frame-efficient-review.json'
    review = json.loads(review_path.read_text())
    assert review['passed'] is True
    assert review['packet_sha256'] == sha256(frame_path.read_bytes()).hexdigest()
    assert review['complete_ordered_coordinates'] == 59169
    assert review['exact_flavour_singlet_dimension'] == 211
    assert 'commuting_transfer' not in sys.modules
    basis = [tuple(map(tuple, word)) for word in frame['full_basis']]
    coordinates = frame['frame_coordinates']
    source_paths = [Path(__file__).resolve(), HERE / 'relations.py',
                    HERE.parent / 'structural_reduction_20261204/dressed_relations.py']
    for name in ('orthogonal_glueball_first_pair', 'orthogonal_glueball_second_sources',
                 'orthogonal_glueball_second_pair'):
        source_paths.append(Path(sys.modules[name].__file__).resolve())
    before = {str(path.relative_to(HERE.parent.parent)): sha256(path.read_bytes()).hexdigest()
              for path in source_paths}
    record = {'status': 'running_literal_all_entry_replay',
              'frame_sha256': sha256(frame_path.read_bytes()).hexdigest(),
              'optimized_packet_sha256': sha256(optimized_path.read_bytes()).hexdigest(),
              'independent_frame_review_sha256': sha256(review_path.read_bytes()).hexdigest(),
              'source_snapshot_before': before,
              'full_ordered_dimension': len(basis), 'frame_dimension': len(coordinates),
              'rows': [], 'mismatches': [], 'exact_entries_compared': 0,
              'native_definition': 'Original DressedRelation.raw and commuting_log, with every literal multiset order, exterior sign, auxiliary matrix entry, one-half trace-log factor and repeated-trace factorial.'}

    def save():
        record.update(cpu_seconds=time.process_time() - cpu,
                      wall_seconds=time.monotonic() - wall,
                      peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        temporary = out.with_suffix('.partial')
        temporary.write_bytes(gzip.compress(compact(record) + b'\n', mtime=0))
        temporary.replace(out)

    save()
    for index, spec in enumerate(specifications()):
        expected = optimized['rows'][index]
        assert expected['index'] == index
        assert json.loads(json.dumps(spec)) == expected['specification']
        relation = HigherScalarRelation(10, 4, spec)
        assert relation.pf_degree == expected['Pfaffian_degree']
        actual = []
        for column, full_column in enumerate(coordinates):
            pause_if_requested()
            value = relation.commuting_coefficient(basis[full_column])
            actual.append(str(value))
            if value != Fraction(expected['coefficients'][column]):
                record['mismatches'].append({'row': index, 'frame_column': column,
                                             'full_column': full_column,
                                             'literal_value': str(value),
                                             'determinant_transfer_value': expected['coefficients'][column]})
        relation.clear()
        record['rows'].append({'index': index, 'coefficients': actual})
        record['exact_entries_compared'] += len(coordinates)
        save()
        print(json.dumps({'completed_rows': index + 1,
                          'entries': record['exact_entries_compared'],
                          'mismatches': len(record['mismatches']),
                          'cpu_seconds': record['cpu_seconds']}), flush=True)
    after = {str(path.relative_to(HERE.parent.parent)): sha256(path.read_bytes()).hexdigest()
             for path in source_paths}
    assert before == after
    assert record['exact_entries_compared'] == 56 * len(coordinates)
    record.update(status=('passed_complete_literal_all_entry_replay'
                          if not record['mismatches'] else 'failed_complete_literal_all_entry_replay'),
                  source_snapshot_after=after)
    save()
    print(json.dumps({'status': record['status'],
                      'entries': record['exact_entries_compared'],
                      'mismatches': len(record['mismatches']),
                      'cpu_seconds': record['cpu_seconds']}), flush=True)
    return record


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--frame', type=Path, required=True)
    parser.add_argument('--optimized', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    run(args.frame, args.optimized, args.out)
