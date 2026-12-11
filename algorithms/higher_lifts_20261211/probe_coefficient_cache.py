"""Complete fixed-prefix source-coefficient replay with final-value caching.

The expected coefficients are validation data from the authenticated native
checkpoint. No first-image or performance gate follows from this control.
"""
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
import argparse
import gc
import gzip
import json
from pathlib import Path
import resource
import time

from first_image_frame import (
    HERE, CyclicDressedRelation, PfaffianCoefficient, PHI, GHOSTS,
    natural_leading_terms, pause_if_requested,
)
from so11_algebra import inverse_natural_trace


def decode_word(word):
    return tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace)
                 for trace in word)


def run(checkpoint_path, maximum_rows, out):
    cpu, wall = time.process_time(), time.monotonic()
    original = json.loads(gzip.decompress(checkpoint_path.read_bytes()))
    assert original['status'] == 'complete_parent_inventory_running_native_contractions'
    assert len(original['contraction_rows']) >= maximum_rows
    snapshot = {name: sha256((HERE.parent.parent / name).read_bytes()).hexdigest()
                for name in original['source_snapshot_before']}
    assert snapshot == original['source_snapshot_before']
    own_hash = sha256(Path(__file__).read_bytes()).hexdigest()
    relation = CyclicDressedRelation(8, dict(pattern=(), indices=(),
                                            plus=(0, 1, 2), minus=(0, 1, 2)))
    relation.project = PfaffianCoefficient(5, 2)
    relation.pf_degree = 23
    relation.letters = 25

    @lru_cache(maxsize=32768)
    def exact_source_coefficient(encoded):
        return relation.coefficient(encoded)

    record = {'status': 'running_fixed_prefix_cache_control',
              'checkpoint_sha256': sha256(checkpoint_path.read_bytes()).hexdigest(),
              'checkpoint_completed_orbits': original['completed_quantum_action_orbits'],
              'source_snapshot_before': snapshot, 'probe_source_sha256_before': own_hash,
              'prescribed_prefix_row_count': maximum_rows,
              'rows': [], 'mismatches': [], 'cache_eviction_interval': 128,
              'full_first_image_decision': False, 'performance_gate_claim': False}

    def save():
        memo = exact_source_coefficient.cache_info()
        record.update(cpu_seconds=time.process_time() - cpu,
                      wall_seconds=time.monotonic() - wall,
                      peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      final_coefficient_cache={'hits': memo.hits, 'misses': memo.misses,
                                               'maximum_entries': memo.maxsize,
                                               'current_entries': memo.currsize})
        temporary = out.with_suffix('.partial')
        temporary.write_bytes(gzip.compress(json.dumps(record, separators=(',', ':')).encode() + b'\n', mtime=0))
        temporary.replace(out)

    save()
    for number, row in enumerate(original['contraction_rows'][:maximum_rows]):
        pause_if_requested()
        parent = decode_word(row['parent'])
        value = Fraction()
        for word, coefficient in natural_leading_terms(parent).items():
            encoded = tuple(tuple((PHI + GHOSTS).index(letter) for letter in trace)
                            for trace in word)
            value += coefficient * exact_source_coefficient(encoded)
        record['rows'].append({'parent': row['parent'], 'source_coefficient': str(value)})
        if value != Fraction(row['source_coefficient']):
            record['mismatches'].append({'prefix_row': number,
                                         'actual': str(value),
                                         'expected': row['source_coefficient']})
        if (number + 1) % 128 == 0:
            relation.clear()
            natural_leading_terms.cache_clear()
            inverse_natural_trace.cache_clear()
            gc.collect()
        if (number + 1) % 100 == 0:
            save()
            print(json.dumps({'prefix_rows': number + 1,
                              'mismatches': len(record['mismatches']),
                              'cache': record['final_coefficient_cache'],
                              'cpu_seconds': record['cpu_seconds']}), flush=True)
    relation.clear()
    after = {name: sha256((HERE.parent.parent / name).read_bytes()).hexdigest()
             for name in original['source_snapshot_before']}
    assert snapshot == after
    assert own_hash == sha256(Path(__file__).read_bytes()).hexdigest()
    record.update(status=('passed_complete_fixed_prefix_cache_control'
                          if not record['mismatches'] else 'failed_complete_fixed_prefix_cache_control'),
                  source_snapshot_after=after,
                  probe_source_sha256_after=own_hash)
    save()
    print(json.dumps({key: record[key] for key in ('status', 'cpu_seconds', 'peak_rss_kib',
                                                 'final_coefficient_cache')}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--checkpoint', type=Path, required=True)
    parser.add_argument('--maximum-rows', type=int, default=1000)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    run(args.checkpoint, args.maximum_rows, args.out)
