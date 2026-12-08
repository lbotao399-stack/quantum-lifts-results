#!/usr/bin/env python3
"""Test a complete I11 recipe bank against the certified 115-boundary span.

Every tested row retains its full native source and image during calculation.
Only the same fixed384 integer image functionals enter rank selection.
The independently certified I10 rank16 supplies the rational upper116.
"""
import os
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
PACKET = HERE.parent
ROOT = PACKET.parents[1]
OLD = ROOT / 'algorithms/sp4_incoming_20261204'
sys.path.insert(0, str(OLD))
import packed_rank as packed
from flint import nmod_mat


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def polynomial_digest(row):
    digest = hashlib.sha256()
    for word, coefficient in sorted(row.items()):
        digest.update(bytes([len(word)]))
        for trace in word:
            digest.update(bytes([len(trace)])); digest.update(trace)
        digest.update(int(coefficient).to_bytes(4, 'little'))
    return digest.hexdigest()


def main(soft_cpu):
    started, wall = time.process_time_ns(), time.monotonic_ns()
    plan = json.loads((HERE / 'image-plan.json').read_text())
    assert plan['code_sha256'] == sha(__file__)
    for name, digest in plan['inputs'].items():
        assert sha(ROOT / name) == digest, name
    bank_path = HERE / 'work/pfaffian-identities-Y11.json.gz'
    bank = json.loads(gzip.decompress(bank_path.read_bytes()))
    assert bank['passed'] and bank['source_pins'] == packed.original.pins()
    assert bank['length'] == 11 and bank['weight'] == [0, 0, 8, 3, 3]
    assert bank['rank'] == 4 and bank['generated_relation_dimension'] == len(bank['recipes']) == 132
    assert bank['formal_dimension'] - bank['native_dimension'] == 9521 - 9389 == 132
    prior_path = PACKET / 'work/packed-rank-Y11.json'
    prior = json.loads(prior_path.read_text())
    archive = json.loads((OLD / 'FROZEN_INPUTS_ARCHIVE.json').read_text())
    inherited = {item['path']: item['sha256'] for item in archive['members']}
    assert sha(prior_path) == inherited['packed-rank-Y11.json']
    assert len(prior['rows']) == len(prior['selected_recipes']) == 115
    independent_path = PACKET / 'work/independent-packed-Y11.json'
    assert sha(independent_path) == inherited['independent-packed-Y11.json']
    independent = json.loads(independent_path.read_text())
    assert independent['passed'] and independent['certified_rank_lower_bound'] == 115
    assert independent['source_sha256'] == sha(prior_path)
    i10 = json.loads((PACKET / 'i10-differential.json').read_text())
    assert i10['passed'] and i10['exact_rational_rank'] == 16
    source_pins = {'plan_sha256': sha(HERE / 'image-plan.json'),
                   'code_sha256': sha(__file__), 'inputs': plan['inputs'],
                   'native_inputs': packed.original.pins()}
    output = HERE / 'boundary-extension.json'
    if output.exists():
        state = json.loads(output.read_text())
        assert state['pins'] == source_pins
    else:
        state = {'schema': 'complete-bank-Sp4-I11-boundary-extension-v1',
                 'pins': source_pins, 'prime': packed.PRIME, 'length': 11,
                 'weight': [0, 0, 8, 3, 3], 'goal': 116,
                 'inherited_rank': 115, 'complete_bank_dimension': 132,
                 'rows': prior['rows'], 'selected_recipes': prior['selected_recipes'],
                 'tested_bank_rows': [], 'next_recipe': 0, 'runs': [],
                 'complete_goal': False, 'complete_bank_tested': False}
    if state['complete_goal'] or state['complete_bank_tested']:
        print(json.dumps({'retained': True, 'rank': len(state['rows']),
                          'complete_goal': state['complete_goal']})); return
    space = packed.original.RowSpace(packed.PRIME)
    for row in state['rows']:
        assert space.add({j: value for j, value in enumerate(row) if value})
    while state['next_recipe'] < 132 and len(state['rows']) < 116:
        if time.process_time_ns() - started >= soft_cpu * 10**9:
            break
        index = state['next_recipe']; recipe = bank['recipes'][index]
        letters = [packed.INDEX[tuple(subset)] for a, b, subset in recipe['letters']]
        assert all(a == b == 0 for a, b, subset in recipe['letters'])
        source = packed.highest(packed.pfaffian(letters, recipe['pattern']))
        image = packed.q(source)
        values = packed.full_features(image)
        added = space.add({j: value for j, value in enumerate(values) if value})
        record = {'bank_index': index, 'letters': letters, 'pattern': recipe['pattern'],
                  'source_terms_mod_prime': len(source), 'image_terms_mod_prime': len(image),
                  'source_sha256': polynomial_digest(source), 'image_sha256': polynomial_digest(image),
                  'image_functionals': values, 'added_to_inherited_span': bool(added)}
        state['tested_bank_rows'].append(record)
        if added:
            state['rows'].append(values)
            state['selected_recipes'].append({key: record[key] for key in
                ['letters', 'pattern', 'source_terms_mod_prime', 'image_terms_mod_prime', 'bank_index']})
        state['next_recipe'] += 1
        packed.write(output, state)
        if state['next_recipe'] % 10 == 0 or added:
            print(json.dumps({'tested': state['next_recipe'], 'rank': len(state['rows']),
                'cpu_ns': time.process_time_ns() - started,
                'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}), flush=True)
    columns = space.pivots
    value = int(nmod_mat([[row[j] for j in columns] for row in state['rows']], packed.PRIME).det())
    assert value
    state['minor'] = {'order': len(columns), 'columns': columns, 'determinant': value}
    state['complete_goal'] = len(columns) == 116
    state['complete_bank_tested'] = state['next_recipe'] == 132
    state['runs'].append({'cpu_ns': time.process_time_ns() - started,
                          'wall_ns': time.monotonic_ns() - wall,
                          'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                          'tested_at_end': state['next_recipe'], 'rank_at_end': len(columns)})
    packed.write(output, state)
    print(json.dumps({'rank': len(columns), 'determinant': value,
                      'complete_goal': state['complete_goal'],
                      'complete_bank_tested': state['complete_bank_tested']}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--soft-cpu', type=int, default=450)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3,) * 2)
    main(args.soft_cpu)
