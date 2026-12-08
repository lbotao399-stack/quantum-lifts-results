#!/usr/bin/env python3
"""Verify one disjoint interval of the fixed195-row certificate.

The frozen producer, full-goal verifier and original plans remain unchanged.
This separately pinned verifier reconstructs every source, complete Q0 image,
and all400 entries of every selected row using the existing independent
945-matching and native-tuple implementation. It is a verification-only
adaptation of the frozen extended verifier to its actual incomplete output.
"""
import os
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'
import argparse
from functools import lru_cache
import json
import hashlib
from pathlib import Path
import resource
import time
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cartan_extension as registered
from cartan_normal_form import polynomial_normal_form

P = registered.P
sha = registered.sha
pins = registered.pins
points = registered.points
packed = registered.packed
HERE = Path(__file__).resolve().parents[1]
PARTITION_HERE = Path(__file__).resolve().parent
PARTITION_PLAN = PARTITION_HERE / 'PLAN.json'
PARTIAL_PLAN = HERE / 'cartan-normalized-verification-plan.json'


def verify(args, plan):
    import verify_augmented_rank as independent
    base = independent.base
    started, wall = time.process_time_ns(), time.monotonic_ns()
    data = json.loads(args.source.read_text())
    assert data['pins'] == pins(plan)
    partial_plan = json.loads(PARTIAL_PLAN.read_text())
    assert partial_plan['verifier_sha256'] == sha(HERE / 'verify_lower_bound_normalized.py')
    scheduling = json.loads(PARTITION_PLAN.read_text())
    assert scheduling['worker_sha256'] == sha(__file__)
    assert scheduling['normalized_verifier_sha256'] == partial_plan['verifier_sha256']
    assert scheduling['source_sha256'] == sha(args.source)
    partition = scheduling['jobs'][args.partition]
    assert partition['id'] == args.partition
    first, stop = partition['start'], partition['stop']
    assert 0 <= first < stop <= 195
    assert partial_plan['normal_form_sha256'] == sha(HERE / 'cartan_normal_form.py')
    assert partial_plan['normal_form_proof_sha256'] == sha(HERE / 'CARTAN_NORMAL_FORM_PROOF.md')
    assert partial_plan['normal_form_controls_sha256'] == sha(HERE / 'cartan-normal-form-controls.json')
    assert json.loads((HERE / 'cartan-normal-form-controls.json').read_text())['passed']
    assert partial_plan['source_sha256'] == sha(args.source)
    target = partial_plan['certified_lower_bound_goal']
    assert target == 195 and not data['complete_goal']
    assert data['prime'] == P and tuple(data['weight']) == (0, 0, 8, 3, 3)
    assert data['length'] == 12 and data['image_buckets'] == 384
    assert data['cartan_points'] == plan['Cartan_points'] == 16
    assert data['goal'] == 196 and len(data['rows']) == len(data['selected_recipes']) == target
    assert data['cartan_assignments'] == points(plan)
    width = 384 + len(data['cartan_assignments'])
    assert all(len(row) == width and all(type(v) is int and 0 <= v < P for v in row) for row in data['rows'])
    columns = data['minor']['columns']
    assert len(columns) == len(set(columns)) == data['minor']['order'] == target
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
            normalized = polynomial_normal_form(row, P)
            self.last_normal_form_terms = len(normalized)
            for word, coefficient in normalized.items():
                for point, value in enumerate(self.word(word)):
                    result[point] += coefficient * value
            return [v % P for v in result]

    verification_pins = {'source_sha256': sha(args.source), **pins(plan),
                         'verifier_sha256': sha(__file__),
                         'partial_verification_plan_sha256': sha(PARTIAL_PLAN),
                         'partition_plan_sha256': sha(PARTITION_PLAN)}
    if args.out.exists():
        result = json.loads(args.out.read_text())
        assert result['pins'] == verification_pins
    else:
        result = {'schema': 'independent-sp4-normalized-verification-partition-v1', 'pins': verification_pins,
                  'passed': False, 'rows': [], 'runs': [],
                  'partition_id': args.partition, 'start': first, 'stop': stop,
                  'full_certificate_verified': False,
                  'completed_rows_sha256': hashlib.sha256(b'[]').hexdigest(),
                  'original_full_goal': 196, 'original_full_goal_achieved': False,
                  'complete_incoming_decision': False,
                  'independence': 'Independent 945 crossing-sign matchings, native tuple words, root projection, native Q0, twelve signed colour entries and dictionary exterior products; no packed arithmetic is used to reconstruct coefficients.'}
    assert result['partition_id'] == args.partition and result['start'] == first and result['stop'] == stop
    assert len(result['rows']) <= stop - first
    prefix = json.dumps(result['rows'], sort_keys=True, separators=(',', ':')).encode()
    assert result['completed_rows_sha256'] == hashlib.sha256(prefix).hexdigest()
    for index, row in enumerate(result['rows'], first):
        assert row['index'] == index and row['recipe'] == data['selected_recipes'][index]
        assert row['complete_row_identical'] is True
        assert row['source_terms'] == row['recipe']['source_terms']
        assert row['image_terms'] == row['recipe']['image_terms']
        for name in ('source_polynomial_sha256', 'image_polynomial_sha256'):
            assert len(row[name]) == 64 and all(c in '0123456789abcdef' for c in row[name])
    controls = independent.exterior_controls()
    cartan = IndependentCartan(data['cartan_assignments'])
    for index in range(first + len(result['rows']), stop):
        if time.process_time_ns()-started >= args.soft_cpu * 10**9:
            break
        recipe = data['selected_recipes'][index]
        assert recipe['pattern'] in (0, 1, 2) and len(recipe['letters']) == 12
        assert all(type(code) is int and 0 <= code < 7 for code in recipe['letters'])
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
                               'complete_row_identical': True,
                               'Cartan_normal_form_terms': cartan.last_normal_form_terms})
        prefix = json.dumps(result['rows'], sort_keys=True, separators=(',', ':')).encode()
        result['completed_rows_sha256'] = hashlib.sha256(prefix).hexdigest()
        packed.write(args.out, result)
        if (index+1) % 5 == 0 or index == stop - 1:
            print(json.dumps({'stage': 'independent_extended_Cartan', 'partition_id': args.partition, 'last_verified_global_row': index, 'verified_rows': len(result['rows']),
                              'cpu_seconds': (time.process_time_ns()-started)/1e9,
                              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}), flush=True)
        if (index+1) % 20 == 0:
            base.native_input.native.differential.cache_clear()
            base.native_input.native.canonical.cache_clear()
            base.native_input.canonical_literal.cache_clear()
    result['passed'] = len(result['rows']) == stop - first
    result['verified_range'] = [first, first + len(result['rows'])]
    result['verified_rows'] = len(result['rows'])
    result['full_native_source_coordinates'] = sum(r['source_terms'] for r in result['rows'])
    result['full_native_image_coordinates'] = sum(r['image_terms'] for r in result['rows'])
    result['exterior_basis_controls'] = controls
    result['partition_complete'] = result['passed']
    result['full_image_functionals_checked'] = len(result['rows']) * 384
    result['Cartan_functionals_checked'] = len(result['rows']) * len(data['cartan_assignments'])
    result['global_minor_checked_here'] = False
    result['runs'].append({'cpu_ns': time.process_time_ns()-started, 'wall_ns': time.monotonic_ns()-wall,
                           'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                           'rows_at_end': len(result['rows']),
                           'cpu_affinity': sorted(os.sched_getaffinity(0))})
    packed.write(args.out, result)
    print(json.dumps({'passed': result['passed'], 'verified_rows': len(result['rows'])}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--partition', type=int, choices=(0, 1), required=True)
    parser.add_argument('--source', type=Path, default=HERE / 'extended-rank.json')
    parser.add_argument('--cpu', type=int)
    parser.add_argument('--soft-cpu', type=int, default=500)
    args = parser.parse_args()
    scheduling = json.loads(PARTITION_PLAN.read_text())
    specification = scheduling['jobs'][args.partition]
    chosen_cpu = specification['preferred_cpu'] if args.cpu is None else args.cpu
    assert chosen_cpu in os.sched_getaffinity(0)
    os.sched_setaffinity(0, {chosen_cpu})
    args.out = PARTITION_HERE / specification['output']
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    verify(args, registered.load_plan())
