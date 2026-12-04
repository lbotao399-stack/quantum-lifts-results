#!/usr/bin/env python3
"""Checkpoint full literal Q0 actions and native minors of identity banks."""
import argparse
import gzip
import json
from pathlib import Path
import pickle
import resource
import time

from relations import (HERE, ROOT, PRIME, WEIGHT, RANK, RowSpace, native,
                       q_literal, sha, pins, checkpoint, minor, write_json, log)


def run(work, length):
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    source = work / f'pfaffian-identities-Y{length}.json.gz'
    bank = json.loads(gzip.decompress(source.read_bytes()))
    assert bank['passed'] and bank['source_pins'] == pins()
    rows = [{native.decoded(word): int(coefficient) for coefficient, word in row}
            for row in bank['relations']]
    code = sha(__file__)
    state_path = work / f'identity-differential-Y{length}-checkpoint.pkl.gz'
    if state_path.exists():
        state = pickle.loads(gzip.decompress(state_path.read_bytes()))
        assert state['identity_bank_sha256'] == sha(source)
        assert state['rank_code_sha256'] == code
    else:
        state = {'images': [], 'identity_bank_sha256': sha(source),
                 'rank_code_sha256': code, 'cpu_ns_by_attempt': []}
    image_space, selected = RowSpace(PRIME), []
    for i, row in enumerate(state['images']):
        if image_space.add(row):
            selected.append(i)
    for i in range(len(state['images']), len(rows)):
        if time.process_time_ns() - cpu >= 540_000_000_000:
            state['cpu_ns_by_attempt'].append(time.process_time_ns() - cpu)
            checkpoint(state_path, state)
            log('bounded_differential_stop', length=length, done=i, total=len(rows),
                rank_lower_bound=len(selected), checkpoint_sha256=sha(state_path))
            return
        image = q_literal(rows[i])
        assert not q_literal(image)
        state['images'].append(image)
        if image_space.add(image):
            selected.append(i)
        if (i + 1) % 20 == 0 or i + 1 == len(rows):
            checkpoint(state_path, state)
            log('identity_differential', length=length, done=i + 1, total=len(rows),
                rational_rank_lower_bound=len(selected),
                cpu_seconds=(time.process_time_ns() - cpu) / 1_000_000_000)
    certificate = minor(state['images'], selected, image_space.pivots)
    state['cpu_ns_by_attempt'].append(time.process_time_ns() - cpu)
    checkpoint(state_path, state)
    result = {'schema': 'complete-identity-differential-native-minor-v1',
              'passed': True, 'length': length, 'weight': WEIGHT, 'rank': RANK,
              'source_identity_dimension': len(rows), 'complete_action_columns': len(rows),
              'rational_rank_lower_bound': len(selected), 'nilpotence_all_columns': True,
              'minor': certificate, 'images': native.export_rows(state['images']),
              'identity_bank_sha256': sha(source), 'source_pins': pins(),
              'rank_code_sha256': code, 'cpu_ns_by_attempt': state['cpu_ns_by_attempt'],
              'current_attempt_wall_ns': time.monotonic_ns() - started,
              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'cohomology_claim': False}
    target = work / f'identity-differential-Y{length}.json.gz'
    write_json(target, result)
    log('complete_identity_differential', length=length, source_dimension=len(rows),
        rational_rank_lower_bound=len(selected), determinant=certificate['determinant'],
        sha256=sha(target))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--length', type=int, choices=(10, 11, 12), required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024 ** 3, 3 * 1024 ** 3))
    run(args.work, args.length)
