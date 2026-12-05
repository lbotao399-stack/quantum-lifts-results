#!/usr/bin/env python3
"""Exact integer coefficient functionals on full literal identity images.

Every coefficient of every processed Q0 image enters one of 512 signed sums.
The map is explicitly linear over Z; injectivity is neither assumed nor needed.
A nonzero feature minor is a characteristic-zero rank lower bound for Q0.
"""
import argparse
from collections import Counter
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path
import pickle
import resource
import time

from relations import (ROOT, HERE, WEIGHT, PRIME, RowSpace, native, q_literal,
                       sha, pins, atomic, write_json, log)
from flint import nmod_mat

BUCKETS = 512
DOMAIN = b'sp4-incoming-full-Q0-integer-functionals-v1\0'


@lru_cache(maxsize=100000)
def functional(word):
    values = bytearray([len(word)])
    for trace in word:
        values.append(len(trace))
        for a, b, theta in trace:
            assert 0 <= a < 256 and 0 <= b < 256
            values.extend((a, b, sum(1 << i for i in theta)))
    digest = hashlib.sha256(DOMAIN + bytes(values)).digest()
    return int.from_bytes(digest[:8], 'big') % BUCKETS, 1 if digest[8] & 1 else -1


def run(work, length):
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    source = work / f'pfaffian-identities-Y{length}-checkpoint.pkl.gz'
    raw = source.read_bytes()
    source_sha = hashlib.sha256(raw).hexdigest()
    data = pickle.loads(gzip.decompress(raw))
    del raw
    assert data['source_pins'] == pins()
    rows = [row for i in sorted(data['blocks']) for row in data['blocks'][i]['rows']]
    recipes = [recipe for i in sorted(data['blocks']) for recipe in data['blocks'][i]['recipes']]
    recipe_hashes = [hashlib.sha256(json.dumps(recipe, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
                     for recipe in recipes]
    destination = work / f'identity-features-Y{length}.json'
    if destination.exists():
        state = json.loads(destination.read_text())
        assert state['feature_code_sha256'] == sha(__file__)
        assert state['recipe_sha256'] == recipe_hashes[:len(state['rows'])]
        assert state['buckets'] == BUCKETS and state['domain_hex'] == DOMAIN.hex()
    else:
        state = {'schema': 'literal-Q0-integer-feature-rank-v1',
                 'feature_code_sha256': sha(__file__), 'rows': [], 'recipe_sha256': [],
                 'image_term_counts': [], 'image_coefficient_l1_norms': [],
                 'buckets': BUCKETS, 'domain_hex': DOMAIN.hex(), 'attempts': []}
    space, selected = RowSpace(PRIME), []
    for i, row in enumerate(state['rows']):
        if space.add({j: value for j, value in enumerate(row) if value}):
            selected.append(i)
    for i in range(len(state['rows']), len(rows)):
        if time.process_time_ns() - cpu >= 535_000_000_000:
            break
        image = q_literal(rows[i])
        values = [0] * BUCKETS
        for word, coefficient in image.items():
            bucket, sign = functional(word)
            values[bucket] += sign * coefficient
        state['image_term_counts'].append(len(image))
        state['image_coefficient_l1_norms'].append(str(sum(abs(c) for c in image.values())))
        del image
        state['rows'].append(values)
        state['recipe_sha256'].append(recipe_hashes[i])
        if space.add({j: value for j, value in enumerate(values) if value}):
            selected.append(i)
        if (i + 1) % 10 == 0 or i + 1 == len(rows):
            write_json(destination, state)
            log('full_Q0_feature_progress', length=length, done=i + 1, total=len(rows),
                rational_rank_lower_bound=len(selected),
                cpu_seconds=(time.process_time_ns() - cpu) / 1_000_000_000,
                peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    matrix = nmod_mat([[state['rows'][i][j] for j in space.pivots] for i in selected], PRIME)
    determinant = int(matrix.det()) if selected else 1
    assert determinant
    state.update({'passed': len(state['rows']) == len(rows), 'rank': 4, 'weight': WEIGHT,
                  'length': length, 'processed_identities': len(state['rows']),
                  'available_identity_count': len(rows), 'full_identity_dimension': data['required_total'],
                  'identity_bank_complete': len(rows) == data['required_total'],
                  'rational_rank_lower_bound': len(selected),
                  'minor': {'prime': PRIME, 'rows': selected, 'columns': space.pivots,
                            'determinant': determinant},
                  'complete_polynomial_images_used': True,
                  'feature_injectivity_assumed': False,
                  'finite_zero_proof': 'The source rows are projected exact Pfaffian rank identities; Q0 preserves the full finite ideal.',
                  'nilpotence_proof': 'The exact generating-letter Q0-squared identity extends as a graded derivation to every full trace polynomial.',
                  'cohomology_claim': False})
    state['attempts'].append({'source_checkpoint_sha256': source_sha,
                              'cpu_ns': time.process_time_ns() - cpu,
                              'wall_ns': time.monotonic_ns() - started,
                              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
    write_json(destination, state)
    log('full_Q0_feature_rank', length=length, processed=len(state['rows']),
        rank_lower_bound=len(selected), determinant=determinant,
        complete_identity_bank=state['identity_bank_complete'], passed=state['passed'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--length', type=int, choices=(10, 11, 12), required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024 ** 3, 3 * 1024 ** 3))
    run(args.work, args.length)
