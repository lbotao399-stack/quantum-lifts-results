#!/usr/bin/env python3
"""Extend the complete native Sp4 Q0/Cartan identity map to sixteen points.

The Cartan assignments are linear functionals on universal trace polynomials,
not an evaluation of a purported Sp4 observable. They distinguish a finite
rank identity that remains nonzero in universal classical cohomology from a
boundary. Every source is still a literal rank-four symplectic identity.
"""
import argparse
import gzip
import json
from pathlib import Path
import pickle
import random
import resource
import time
from functools import lru_cache

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sp4_incoming_20261204"))
import packed_rank as engine
from flint import nmod_mat

P = engine.PRIME
CARTAN_RANK = 6
POINTS = 16


def assignments():
    result = []
    for point in range(POINTS):
        rng = random.Random(202612046600 + point)
        letters = []
        for subset in engine.SUBSETS:
            colours = []
            for _ in range(CARTAN_RANK):
                if len(subset) == 1:
                    colours.append([rng.randrange(P), 0, 0, 0])
                elif len(subset) == 2:
                    colours.append([0, rng.randrange(P), rng.randrange(P), 0])
                else:
                    colours.append([0, 0, 0, rng.randrange(P)])
            letters.append(colours)
        result.append(letters)
    return result


CARTAN = assignments()


def multiply(x, y):
    return ((x[0]*y[0]) % P,
            (x[0]*y[1]+x[1]*y[0]) % P,
            (x[0]*y[2]+x[2]*y[0]) % P,
            (x[0]*y[3]+x[3]*y[0]+x[1]*y[2]-x[2]*y[1]) % P)


@lru_cache(maxsize=120000)
def trace_values(trace):
    if len(trace) % 2:
        return ((0, 0, 0, 0),) * POINTS
    values = []
    for point in CARTAN:
        total = [0] * 4
        for colour in range(CARTAN_RANK):
            value = (1, 0, 0, 0)
            for letter in trace:
                value = multiply(value, point[letter][colour])
            for i in range(4):
                total[i] += 2 * value[i]
        values.append(tuple(v % P for v in total))
    return tuple(values)


@lru_cache(maxsize=120000)
def word_values(word):
    values = [(1, 0, 0, 0)] * POINTS
    for trace in word:
        component = trace_values(trace)
        values = [multiply(a, b) for a, b in zip(values, component)]
    return tuple(v[3] for v in values)


def cartan_values(row):
    result = [0] * POINTS
    for word, coefficient in row.items():
        for i, value in enumerate(word_values(word)):
            result[i] += coefficient * value
    return [v % P for v in result]


def run(old_work, output, soft_cpu):
    started, wall = time.process_time_ns(), time.monotonic_ns()
    plan_path = Path(__file__).resolve().parent / 'REGISTER.json'
    plan = json.loads(plan_path.read_text())
    assert engine.original.sha(__file__) == plan['augmented_code_sha256']
    assert engine.original.sha(engine.__file__) == plan['frozen_packed_code_sha256']
    prior_path = old_work / 'packed-rank-Y12.json'
    bank_path = old_work / 'pfaffian-identities-Y12-checkpoint.pkl.gz'
    assert engine.original.sha(prior_path) == plan['prior_packed_checkpoint_sha256']
    assert engine.original.sha(bank_path) == plan['prior_literal_checkpoint_sha256']
    prior = json.loads(prior_path.read_text())
    assert prior['original_source_pins'] == engine.original.pins()
    raw = bank_path.read_bytes()
    bank = pickle.loads(gzip.decompress(raw))
    assert bank['source_pins'] == engine.original.pins()
    inherited = list(prior['selected_recipes'])
    for key in sorted(bank['blocks']):
        for recipe in bank['blocks'][key]['recipes']:
            inherited.append({'letters': [engine.INDEX[tuple(s)] for a, b, s in recipe['letters']],
                              'pattern': recipe['pattern'], 'origin': 'prior_literal_identity_bank'})
    del bank, raw
    if output.exists():
        state = json.loads(output.read_text())
        assert state['plan_sha256'] == engine.original.sha(plan_path)
        assert state['original_source_pins'] == engine.original.pins()
        assert state['cartan_assignments'] == CARTAN
        assert state['source_sha256'] == engine.original.sha(__file__)
    else:
        state = {'schema': 'complete-identity-Q0-Cartan-rank-v1', 'length': 12,
                 'weight': engine.WEIGHT, 'group': 'Sp4', 'prime': P, 'goal': 196,
                 'source_sha256': engine.original.sha(__file__), 'plan_sha256': engine.original.sha(plan_path),
                 'frozen_packed_code_sha256': engine.original.sha(engine.__file__),
                 'original_source_pins': engine.original.pins(),
                 'feature_domain_hex': engine.DOMAIN.hex(), 'buckets': engine.BUCKETS,
                 'map': 'complete_Q0_image_and_stable_Cartan_restriction',
                 'cartan_rank': CARTAN_RANK, 'cartan_assignments': CARTAN,
                 'rows': [], 'selected_recipes': [], 'inherited_index': 0,
                 'random_attempts': 0, 'rng_state': None, 'runs': [], 'complete_goal': False}
    if state['complete_goal']:
        print(json.dumps({'retained': output.name, 'rank': len(state['rows'])}), flush=True)
        return
    rng = random.Random(202612046699)
    if state['rng_state'] is not None:
        r = state['rng_state']; rng.setstate((r[0], tuple(r[1]), r[2]))
    contents = [tuple(engine.INDEX[s] for a, b, s in c) for c in engine.original.native.contents(engine.WEIGHT, 12)]
    space = engine.original.RowSpace(P)
    for row in state['rows']:
        assert space.add({j: v for j, v in enumerate(row) if v})
    while len(state['rows']) < state['goal'] and (time.process_time_ns()-started)/10**9 < soft_cpu:
        if state['inherited_index'] < len(inherited):
            index = state['inherited_index']; recipe = inherited[index]
            state['inherited_index'] += 1
            letters, pattern = recipe['letters'], recipe['pattern']
            origin = {'inherited_recipe_index': index}
        else:
            attempt = state['random_attempts']
            letters = list(contents[attempt % len(contents)]); rng.shuffle(letters)
            pattern = (attempt // len(contents)) % 3
            state['random_attempts'] += 1
            origin = {'random_attempt': attempt}
        source = engine.highest(engine.pfaffian(letters, pattern))
        image = engine.q(source)
        values = engine.full_features(image) + cartan_values(source)
        if space.add({j: v for j, v in enumerate(values) if v}):
            state['rows'].append(values)
            state['selected_recipes'].append({'letters': letters, 'pattern': pattern,
                                             'source_terms_mod_prime': len(source),
                                             'image_terms_mod_prime': len(image), **origin})
            if len(state['rows']) % 10 == 0 or len(state['rows']) == state['goal']:
                print(json.dumps({'stage': 'full_augmented_rank', 'rank_lower_bound': len(state['rows']),
                                  'goal': state['goal'], 'inherited_index': state['inherited_index'],
                                  'random_attempts': state['random_attempts'],
                                  'cpu_seconds': (time.process_time_ns()-started)/10**9,
                                  'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}), flush=True)
        state['rng_state'] = rng.getstate()
        if (state['inherited_index']+state['random_attempts']) % 10 == 0 or len(state['rows']) == state['goal']:
            engine.write(output, state)
    columns = space.pivots
    determinant = int(nmod_mat([[row[j] for j in columns] for row in state['rows']], P).det())
    assert determinant
    state['minor'] = {'columns': columns, 'determinant': determinant, 'order': len(columns)}
    state['complete_goal'] = len(state['rows']) == state['goal']
    state['runs'].append({'cpu_ns': time.process_time_ns()-started, 'wall_ns': time.monotonic_ns()-wall,
                          'rank_at_end': len(state['rows']), 'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
    engine.write(output, state)
    print(json.dumps({'rank_lower_bound': len(columns), 'determinant': determinant,
                      'goal_complete': state['complete_goal']}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--old-work', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--soft-cpu', type=int, default=525)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3*1024**3, 3*1024**3))
    run(args.old_work, args.out, args.soft_cpu)
