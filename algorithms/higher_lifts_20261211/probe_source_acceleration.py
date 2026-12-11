"""Every fixed-prefix coefficient and complete native action under acceleration."""
from fractions import Fraction
from hashlib import sha256
import argparse
import gc
import gzip
import json
from pathlib import Path
import sys
import resource
import time

from first_image_frame import (HERE, CyclicDressedRelation, PfaffianCoefficient,
                               natural_leading_terms, Q1d_multi, pause_if_requested)
from source_acceleration import SourceCoefficientCache, native_source_action
from so11_algebra import inverse_natural_trace


def decode_word(word):
    return tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace)
                 for trace in word)


def run(checkpoint_path, maximum_rows, out):
    checkpoint_path = checkpoint_path.resolve()
    cpu, wall = time.process_time(), time.monotonic()
    checkpoint_bytes = checkpoint_path.read_bytes()
    checkpoint_hash = sha256(checkpoint_bytes).hexdigest()
    original = json.loads(gzip.decompress(checkpoint_bytes))
    assert original['status'] == 'complete_parent_inventory_running_native_contractions'
    assert len(original['contraction_rows']) >= maximum_rows
    original_snapshot = {name: sha256((HERE.parent.parent / name).read_bytes()).hexdigest()
                         for name in original['source_snapshot_before']}
    assert original_snapshot == original['source_snapshot_before']
    extra_paths = [Path(__file__).resolve(), HERE / 'source_acceleration.py',
                   Path(sys.modules['fortuity.full.q1'].__file__).resolve(),
                   Path(sys.modules['fortuity.full.letters'].__file__).resolve()]
    extra_snapshot = {str(path.relative_to(HERE.parent.parent)): sha256(path.read_bytes()).hexdigest()
                      for path in extra_paths}
    relation = CyclicDressedRelation(8, dict(pattern=(), indices=(),
                                            plus=(0, 1, 2), minus=(0, 1, 2)))
    relation.project = PfaffianCoefficient(5, 2)
    relation.pf_degree = 23
    relation.letters = 25
    cache = SourceCoefficientCache(relation)
    record = {'status': 'running_complete_fixed_prefix_acceleration_control',
              'checkpoint_path': str(checkpoint_path.relative_to(HERE.parent.parent)),
              'checkpoint_sha256': checkpoint_hash,
              'checkpoint_completed_orbits': original['completed_quantum_action_orbits'],
              'source_snapshot_before': original_snapshot,
              'acceleration_snapshot_before': extra_snapshot,
              'prescribed_prefix_row_count': maximum_rows, 'rows': [],
              'source_mismatches': [], 'full_action_mismatches': [],
              'cache_eviction_interval': 128,
              'full_first_image_decision': False, 'performance_gate_claim': False}

    def save():
        assert sha256(checkpoint_path.read_bytes()).hexdigest() == checkpoint_hash
        record.update(cpu_seconds=time.process_time() - cpu,
                      wall_seconds=time.monotonic() - wall,
                      peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      source_coefficient_cache=cache.statistics())
        temporary = out.with_suffix('.partial')
        temporary.write_bytes(gzip.compress(json.dumps(record, separators=(',', ':')).encode() + b'\n', mtime=0))
        temporary.replace(out)

    for number, row in enumerate(original['contraction_rows'][:maximum_rows]):
        pause_if_requested()
        parent = decode_word(row['parent'])
        action = native_source_action(parent)
        original_action = Q1d_multi(parent, 19, 'SO_odd')
        if action != original_action:
            differences = [[word, str(action.get(word, 0)), str(original_action.get(word, 0))]
                           for word in sorted(set(action) | set(original_action))
                           if action.get(word, 0) != original_action.get(word, 0)]
            record['full_action_mismatches'].append({'prefix_row': number,
                                                     'differences': differences})
        value = sum((coefficient * cache.coefficient(word)
                     for word, coefficient in natural_leading_terms(parent).items()), Fraction())
        record['rows'].append({'parent': row['parent'], 'source_coefficient': str(value),
                               'complete_action_term_count': len(action)})
        if value != Fraction(row['source_coefficient']):
            record['source_mismatches'].append({'prefix_row': number, 'actual': str(value),
                                                'expected': row['source_coefficient']})
        if (number + 1) % 128 == 0:
            relation.clear()
            natural_leading_terms.cache_clear()
            inverse_natural_trace.cache_clear()
            gc.collect()
        if (number + 1) % 100 == 0:
            save()
            print(json.dumps({'prefix_rows': number + 1,
                              'source_mismatches': len(record['source_mismatches']),
                              'full_action_mismatches': len(record['full_action_mismatches']),
                              'cache': record['source_coefficient_cache'],
                              'cpu_seconds': record['cpu_seconds']}), flush=True)
    relation.clear()
    after = {name: sha256((HERE.parent.parent / name).read_bytes()).hexdigest()
             for name in original_snapshot}
    extra_after = {str(path.relative_to(HERE.parent.parent)): sha256(path.read_bytes()).hexdigest()
                   for path in extra_paths}
    assert after == original_snapshot and extra_after == extra_snapshot
    record.update(status=('passed_complete_fixed_prefix_acceleration_control'
                          if not record['source_mismatches'] and not record['full_action_mismatches']
                          else 'failed_complete_fixed_prefix_acceleration_control'),
                  source_snapshot_after=after, acceleration_snapshot_after=extra_after)
    save()
    print(json.dumps({key: record[key] for key in ('status', 'cpu_seconds', 'peak_rss_kib',
                                                 'source_coefficient_cache')}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--checkpoint', type=Path, required=True)
    parser.add_argument('--maximum-rows', type=int, default=1000)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    run(args.checkpoint, args.maximum_rows, args.out)
