#!/usr/bin/env python3
"""Registered deterministic long-path role support for the missing I11 rows."""
import argparse
from collections import defaultdict
import itertools
import json
from pathlib import Path
import resource
import time

import relations as original
import integer_projector
from compact_identities import digest, vector
from flint import nmod_mat


def pairings(letters):
    if not letters:
        return {()}
    first, rest = letters[0], letters[1:]
    answer = set()
    for i, second in enumerate(rest):
        for tail in pairings(rest[:i] + rest[i + 1:]):
            answer.add(tuple(sorted((tuple(sorted((first, second))),) + tail)))
    return answer


def plan(work):
    contents = defaultdict(list)
    stable = original.blocks.dimensions(original.WEIGHT, 11, 11, original.native)
    for content in original.native.contents(original.WEIGHT, 11):
        contents[original.blocks.content_skeleton(content)].append(content)
    content_list = contents[sorted(stable)[1]]
    variants = []
    for content_id, content in enumerate(content_list):
        fermions = tuple(letter for letter in content if len(letter[2]) == 2)
        scalars = tuple(letter for letter in content if len(letter[2]) == 1)
        assert len(fermions) == 3 and len(scalars) == 8
        rows = []
        for scalar_pairs in sorted(pairings(tuple(sorted(scalars)))):
            for ordered in sorted(set(itertools.permutations(fermions))):
                letters = [None] * 11
                for slot, letter in zip((0, 10, 1), ordered):
                    letters[slot] = letter
                for slots, pair in zip(((2, 3), (4, 5), (6, 7), (8, 9)), scalar_pairs):
                    for slot, letter in zip(slots, pair):
                        letters[slot] = letter
                rows.append({'content_id': content_id, 'letters': [[a, b, list(theta)] for a, b, theta in letters],
                             'pattern': 0, 'long_path_slots': [0, 10, 1]})
        variants.append(rows)
    recipes = [rows[i] for i in range(max(map(len, variants))) for rows in variants if i < len(rows)]
    result = {'schema': 'Sp4-I11-deterministic-long-path-support-plan-v1',
        'weight': original.WEIGHT, 'length': 11, 'rank': 4, 'block': 1,
        'content_count': len(content_list), 'per_content_recipe_counts': list(map(len, variants)),
        'ordering': 'Round-robin across the fixed ten contents; within each content lexicographic unordered scalar-pair multisets, then distinct ordered fermions on slots0,10,1.',
        'recipes': recipes, 'soft_cpu_seconds': 100, 'hard_cpu_seconds': 120,
        'memory_bytes': 3 * 1024 ** 3, 'initial_union_rank_lower': 130,
        'initial_Q0_image_rank_lower': 114, 'retain_source_new_even_if_image_dependent': True,
        'score_claim': False, 'source_pins': original.pins(),
        'implementation_sha256': {str(Path(p).relative_to(original.ROOT)): original.sha(p)
                                  for p in (__file__, integer_projector.__file__)}}
    destination = work / 'long-path-screen-plan.json'
    assert not destination.exists()
    original.write_json(destination, result)
    original.log('long_path_screen_registered', contents=len(content_list), recipes=len(recipes),
                 sha256=original.sha(destination))


def run(work):
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    source = work / 'long-path-screen-plan.json'
    registration = json.loads(source.read_text())
    assert registration['source_pins'] == original.pins()
    for name, value in registration['implementation_sha256'].items():
        assert original.sha(original.ROOT / name) == value
    union = json.loads((work / 'identity-union-Y11.json').read_text())
    images = json.loads((work / 'identity-features-Y11.json').read_text())
    source_values = union['cochain_features'][:]
    image_values = images['rows'][:] + [[0] * len(images['rows'][0]) for _ in range(16)]
    source_space, image_space = original.RowSpace(original.PRIME), original.RowSpace(original.PRIME)
    source_selected, image_selected = [], []
    for i, values in enumerate(source_values):
        if source_space.add({j: value for j, value in enumerate(values) if value}):
            source_selected.append(i)
    for i, values in enumerate(image_values):
        if image_space.add({j: value for j, value in enumerate(values) if value}):
            image_selected.append(i)
    assert len(source_selected) == 130 and len(image_selected) == 114
    result = {'plan_sha256': original.sha(source), 'outcomes': [], 'initial_source_count': len(source_values),
              'source_union_features': source_values, 'Q0_image_features': image_values,
              'source_union_input_sha256': original.sha(work / 'identity-union-Y11.json'),
              'Q0_image_input_sha256': original.sha(work / 'identity-features-Y11.json'),
              'full_literal_Q0_used': True, 'feature_injectivity_assumed': False,
              'exact_Q0_rank_claim': False, 'cohomology_claim': False, 'score_claim': False}
    destination = work / 'long-path-screen-result.json'
    cache = work / 'long-path-screen-rows'
    cache.mkdir(exist_ok=True)
    for i, recipe in enumerate(registration['recipes']):
        if time.process_time_ns() - cpu >= registration['soft_cpu_seconds'] * 1_000_000_000:
            break
        letters = tuple((a, b, tuple(theta)) for a, b, theta in recipe['letters'])
        raw = original.relation(letters, 4, 0, original.canonical_literal)
        row = integer_projector.highest(raw, original.WEIGHT)
        image = original.q_literal(row)
        values, image_feature = vector(row), vector(image)
        source_new = source_space.add({j: value for j, value in enumerate(values) if value})
        image_new = image_space.add({j: value for j, value in enumerate(image_feature) if value})
        index = len(source_values)
        source_values.append(values)
        image_values.append(image_feature)
        if source_new:
            source_selected.append(index)
        if image_new:
            image_selected.append(index)
        record = {'recipe_index': i, 'source_terms': len(row), 'Q0_image_terms': len(image),
                  'literal_Q0_zero': not image, 'source_new': source_new, 'image_new': image_new,
                  'source_polynomial_sha256': digest(row), 'Q0_image_sha256': digest(image)}
        if source_new or image_new:
            path = cache / f'row-{i:04d}.pkl.gz'
            original.checkpoint(path, row)
            record.update({'retained_row_file': str(path.relative_to(work)), 'row_file_sha256': original.sha(path)})
        result['outcomes'].append(record)
        original.write_json(destination, result)
        original.log('long_path_screen_progress', tested=i + 1, source_rank_lower=len(source_selected),
            image_rank_lower=len(image_selected), source_new=source_new, image_new=image_new,
            literal_Q0_zero=not image, cpu_seconds=(time.process_time_ns() - cpu) / 1_000_000_000)
        if len(source_selected) == 132 and len(image_selected) == 116:
            break
    for name, values, selected, space in (
            ('source_union', source_values, source_selected, source_space),
            ('Q0_image', image_values, image_selected, image_space)):
        determinant = int(nmod_mat([[values[i][j] for j in space.pivots] for i in selected], original.PRIME).det())
        assert determinant
        result[name + '_rank_lower_bound'] = len(selected)
        result[name + '_minor'] = {'prime': original.PRIME, 'rows': selected,
                                 'columns': space.pivots, 'determinant': determinant}
    result['resources'] = {'cpu_ns': time.process_time_ns() - cpu,
        'wall_ns': time.monotonic_ns() - started,
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    result['passed'] = True
    result['untested_recipe_count'] = len(registration['recipes']) - len(result['outcomes'])
    original.write_json(destination, result)
    original.log('long_path_screen_complete', source_rank_lower=len(source_selected),
                 image_rank_lower=len(image_selected), tested=len(result['outcomes']),
                 cpu_seconds=result['resources']['cpu_ns'] / 1_000_000_000)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('plan', 'run'))
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (120, 125))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024 ** 3, 3 * 1024 ** 3))
    (plan if args.action == 'plan' else run)(args.work)
