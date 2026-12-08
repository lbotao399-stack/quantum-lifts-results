#!/usr/bin/env python3
"""More Cartan functionals on the complete incoming Sp4 identity domain.

The fixed four-point trial is retained. This is a distinct registered trial,
with unchanged rational Pfaffian identities, highest projection and Q0.
Production uses packed words; verification rebuilds native tuple words from
the independent matching expansion and uses dictionary exterior arithmetic.
"""
import os
for _name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_name] = '1'
import argparse
from collections import Counter
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path
import pickle
import random
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / 'sp4_incoming_20261204'
sys.path.insert(0, str(OLD))
import packed_rank as packed
from flint import nmod_mat

P = 1000003
PLAN = HERE / 'cartan-extension-plan.json'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def points(plan):
    output = []
    for seed in plan['Cartan_point_seeds']:
        rng = random.Random(seed)
        point = []
        for subset in packed.SUBSETS:
            values = []
            for _ in range(plan['Cartan_positive_colours']):
                if len(subset) == 1:
                    values.append([rng.randrange(P), 0, 0, 0])
                elif len(subset) == 2:
                    values.append([0, rng.randrange(P), rng.randrange(P), 0])
                else:
                    values.append([0, 0, 0, rng.randrange(P)])
            point.append(values)
        output.append(point)
    return output


def multiply(a, b):
    return (a[0]*b[0] % P,
            (a[0]*b[1]+a[1]*b[0]) % P,
            (a[0]*b[2]+a[2]*b[0]) % P,
            (a[0]*b[3]+a[3]*b[0]+a[1]*b[2]-a[2]*b[1]) % P)


class PackedCartan:
    def __init__(self, assignments):
        self.assignments = assignments
        self.count = len(assignments)

    @lru_cache(maxsize=60000)
    def trace(self, word):
        if len(word) % 2:
            return ((0, 0, 0, 0),) * self.count
        answer = []
        for point in self.assignments:
            total = [0, 0, 0, 0]
            for colour in range(len(point[0])):
                value = (1, 0, 0, 0)
                for letter in word:
                    value = multiply(value, point[letter][colour])
                for j in range(4):
                    total[j] += 2 * value[j]
            answer.append(tuple(v % P for v in total))
        return tuple(answer)

    @lru_cache(maxsize=60000)
    def word(self, word):
        answer = [(1, 0, 0, 0)] * self.count
        for trace in word:
            answer = [multiply(a, b) for a, b in zip(answer, self.trace(trace))]
        return tuple(a[3] for a in answer)

    def polynomial(self, row):
        answer = [0] * self.count
        for word, coefficient in row.items():
            for j, value in enumerate(self.word(word)):
                answer[j] += coefficient * value
        return [v % P for v in answer]


def load_plan():
    plan = json.loads(PLAN.read_text())
    assert plan['code_sha256'] == sha(__file__)
    assert plan['prime'] == P and plan['goal'] == 196
    assert len(plan['Cartan_point_seeds']) == plan['Cartan_points']
    assert plan['Cartan_positive_colours'] == 6
    for name, digest in plan['dependencies'].items():
        assert sha(OLD / name) == digest, name
    return plan


def pins(plan):
    return {'plan_sha256': sha(PLAN), 'code_sha256': sha(__file__),
            'dependencies': plan['dependencies'],
            'native_inputs': packed.original.pins()}


def build(args, plan):
    started, wall = time.process_time_ns(), time.monotonic_ns()
    for name, digest in plan['input_checkpoints'].items():
        assert sha(args.old_work / name) == digest, name
    prior = json.loads((args.old_work / 'packed-rank-Y12.json').read_text())
    assert prior['original_source_pins'] == packed.original.pins()
    bank = pickle.loads(gzip.decompress((args.old_work / 'pfaffian-identities-Y12-checkpoint.pkl.gz').read_bytes()))
    assert bank['source_pins'] == packed.original.pins()
    recipes = list(prior['selected_recipes'])
    for key in sorted(bank['blocks']):
        for recipe in bank['blocks'][key]['recipes']:
            recipes.append({'letters': [packed.INDEX[tuple(s)] for a, b, s in recipe['letters']],
                            'pattern': recipe['pattern']})
    del bank
    assignments = points(plan)
    if args.out.exists():
        state = json.loads(args.out.read_text())
        assert state['pins'] == pins(plan) and state['cartan_assignments'] == assignments
    else:
        state = {'schema': 'sp4-extended-Cartan-full-identity-rank-v1',
                 'pins': pins(plan), 'prime': P, 'goal': 196,
                 'weight': packed.WEIGHT, 'length': 12,
                 'cartan_assignments': assignments,
                 'cartan_points': len(assignments), 'image_buckets': 384,
                 'rows': [], 'selected_recipes': [], 'next_recipe': 0,
                 'random_attempts': 0, 'rng_state': None, 'runs': [],
                 'complete_goal': False}
    if state['complete_goal']:
        print(json.dumps({'retained': str(args.out), 'rank': 196}), flush=True)
        return
    rng = random.Random(plan['extra_recipe_seed'])
    if state['rng_state'] is not None:
        old = state['rng_state']; rng.setstate((old[0], tuple(old[1]), old[2]))
    contents = [tuple(packed.INDEX[s] for a, b, s in c)
                for c in packed.original.native.contents(packed.WEIGHT, 12)]
    space = packed.original.RowSpace(P)
    for row in state['rows']:
        assert space.add({j: value for j, value in enumerate(row) if value})
    cartan = PackedCartan(assignments)
    while len(state['rows']) < 196 and time.process_time_ns() - started < args.soft_cpu * 10**9:
        index = state['next_recipe']
        if index < len(recipes):
            recipe = recipes[index]
            letters, pattern = recipe['letters'], recipe['pattern']
            origin = {'inherited_recipe_index': index}
        else:
            attempt = state['random_attempts']
            letters = list(contents[attempt % len(contents)]); rng.shuffle(letters)
            pattern = (attempt // len(contents)) % 3
            state['random_attempts'] += 1
            origin = {'new_recipe_index': attempt}
        source = packed.highest(packed.pfaffian(letters, pattern))
        image = packed.q(source)
        values = packed.full_features(image) + cartan.polynomial(source)
        if space.add({j: value for j, value in enumerate(values) if value}):
            state['rows'].append(values)
            state['selected_recipes'].append({'letters': list(letters), 'pattern': pattern,
                                              'source_terms': len(source), 'image_terms': len(image), **origin})
            if len(state['rows']) % 10 == 0 or len(state['rows']) == 196:
                print(json.dumps({'stage': 'extended_Cartan_rank', 'rank': len(state['rows']),
                                  'recipe': index, 'cpu_seconds': (time.process_time_ns()-started)/1e9,
                                  'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}), flush=True)
        state['next_recipe'] += 1
        state['rng_state'] = rng.getstate()
        if state['next_recipe'] % 5 == 0 or len(state['rows']) == 196:
            packed.write(args.out, state)
    columns = space.pivots
    determinant = int(nmod_mat([[row[j] for j in columns] for row in state['rows']], P).det())
    assert determinant
    state['minor'] = {'order': len(columns), 'columns': columns, 'determinant': determinant}
    state['Q0_feature_rank'] = nmod_mat([row[:384] for row in state['rows']], P).rank()
    state['complete_goal'] = len(columns) == 196
    state['runs'].append({'cpu_ns': time.process_time_ns()-started, 'wall_ns': time.monotonic_ns()-wall,
                          'rank_at_end': len(columns), 'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
    packed.write(args.out, state)
    print(json.dumps({'rank': len(columns), 'Q0_feature_rank': state['Q0_feature_rank'],
                      'complete': state['complete_goal'], 'determinant': determinant}), flush=True)


def verify(args, plan):
    import verify_augmented_rank as independent
    base = independent.base
    started, wall = time.process_time_ns(), time.monotonic_ns()
    data = json.loads(args.source.read_text())
    assert data['pins'] == pins(plan) and data['complete_goal']
    assert data['goal'] == 196 and len(data['rows']) == len(data['selected_recipes']) == 196
    assert data['cartan_assignments'] == points(plan)
    width = 384 + len(data['cartan_assignments'])
    assert all(len(row) == width and all(type(v) is int and 0 <= v < P for v in row) for row in data['rows'])
    columns = data['minor']['columns']
    assert len(columns) == len(set(columns)) == data['minor']['order'] == 196
    assert all(type(j) is int and 0 <= j < width for j in columns)

    class IndependentCartan(independent.Cartan):
        def __init__(self, assignments):
            self.values = []
            for point in assignments:
                colours = []
                for signed_colour in range(12):
                    sign = 1 if signed_colour < 6 else -1
                    entries = {}
                    for code, subset in enumerate(base.SUBSETS):
                        raw = point[code][signed_colour % 6]
                        entry = {monomial: sign * value % P for monomial, value in zip(independent.MONOMIALS, raw) if value}
                        assert all(len(monomial) % 2 == (len(subset)+1) % 2 for monomial in entry)
                        entries[(0, 0, subset)] = entry
                    colours.append(entries)
                self.values.append(colours)

        @lru_cache(maxsize=60000)
        def word(self, word):
            result = []
            for point in range(len(self.values)):
                product = {(): 1}
                for trace in word:
                    product = independent.exterior_multiply(product, self.trace(trace, point))
                result.append(product.get((0, 1), 0))
            return tuple(result)

        def polynomial(self, row):
            result = [0] * len(self.values)
            for word, coefficient in row.items():
                for point, value in enumerate(self.word(word)):
                    result[point] += coefficient * value
            return [v % P for v in result]

    verification_pins = {'source_sha256': sha(args.source), **pins(plan)}
    if args.out.exists():
        result = json.loads(args.out.read_text())
        assert result['pins'] == verification_pins
    else:
        result = {'schema': 'independent-sp4-extended-Cartan-rank-v1', 'pins': verification_pins,
                  'passed': False, 'rows': [], 'runs': [],
                  'independence': 'Independent 945 crossing-sign matchings, native tuple words, root projection, native Q0, twelve signed colour entries and dictionary exterior products; no packed arithmetic is used to reconstruct coefficients.'}
    for index, row in enumerate(result['rows']):
        assert row['index'] == index and row['recipe'] == data['selected_recipes'][index]
    controls = independent.exterior_controls()
    cartan = IndependentCartan(data['cartan_assignments'])
    for index in range(len(result['rows']), 196):
        if time.process_time_ns()-started >= args.soft_cpu * 10**9:
            break
        recipe = data['selected_recipes'][index]
        assert recipe['pattern'] in (0, 1, 2) and len(recipe['letters']) == 12
        letters = tuple((0, 0, base.SUBSETS[code]) for code in recipe['letters'])
        assert tuple(sum(i in subset for _, _, subset in letters) for i in range(3)) == (8, 3, 3)
        source = base.project(independent.pfaffian(letters, recipe['pattern']))
        image = base.reduce(base.native_input.native.q(source))
        assert len(source) == recipe['source_terms'] and len(image) == recipe['image_terms']
        features = [0] * 384
        for word, coefficient in image.items():
            slot, sign = base.functional(word); features[slot] += sign * coefficient
        values = [v % P for v in features] + cartan.polynomial(source)
        assert values == data['rows'][index], index
        result['rows'].append({'index': index, 'recipe': recipe, 'source_terms': len(source), 'image_terms': len(image),
                               'source_polynomial_sha256': independent.polynomial_digest(source),
                               'image_polynomial_sha256': independent.polynomial_digest(image),
                               'complete_row_identical': True})
        packed.write(args.out, result)
        if (index+1) % 5 == 0 or index == 195:
            print(json.dumps({'stage': 'independent_extended_Cartan', 'verified_rows': index+1,
                              'cpu_seconds': (time.process_time_ns()-started)/1e9,
                              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}), flush=True)
        if (index+1) % 20 == 0:
            base.native_input.native.differential.cache_clear()
            base.native_input.native.canonical.cache_clear()
            base.native_input.canonical_literal.cache_clear()
    result['passed'] = len(result['rows']) == 196
    result['verified_rows'] = len(result['rows'])
    result['full_native_source_coordinates'] = sum(r['source_terms'] for r in result['rows'])
    result['full_native_image_coordinates'] = sum(r['image_terms'] for r in result['rows'])
    result['exterior_basis_controls'] = controls
    if result['passed']:
        determinant = base.determinant([[row[j] for j in columns] for row in data['rows']])
        assert determinant == data['minor']['determinant'] and determinant
        result['certified_rank_lower_bound'] = 196
        result['minor'] = {'order': 196, 'prime': P, 'determinant': determinant,
                           'method': 'Independent standard-library modular Gaussian elimination'}
        result['full_image_functionals_checked'] = 196*384
        result['Cartan_functionals_checked'] = 196*len(data['cartan_assignments'])
    result['runs'].append({'cpu_ns': time.process_time_ns()-started, 'wall_ns': time.monotonic_ns()-wall,
                           'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                           'rows_at_end': len(result['rows'])})
    packed.write(args.out, result)
    print(json.dumps({'passed': result['passed'], 'verified_rows': len(result['rows'])}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('build', 'verify'))
    parser.add_argument('--old-work', type=Path, default=HERE/'work')
    parser.add_argument('--source', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--soft-cpu', type=int, default=500)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3*1024**3, 3*1024**3))
    plan = load_plan()
    (build if args.stage == 'build' else verify)(args, plan)
