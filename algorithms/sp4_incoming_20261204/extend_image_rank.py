#!/usr/bin/env python3
"""Select additional exact Pfaffian identities by their complete Q0 images.

The 512 integer functionals are used only for nonzero-minor lower bounds.
Every coefficient of each literal Q0 image is included. A dependent functional
vector only rejects a proposed certificate row; it never proves dependence of
the original polynomial. The complete identity dimensions come separately
from characters. Selected source polynomials are retained one at a time.
"""
import argparse
from collections import defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import pickle
import random
import resource
import time

import relations as original
import identity_features as features
import integer_projector
from flint import nmod_mat


def feature_vector(row):
    values = [0] * features.BUCKETS
    for word, coefficient in row.items():
        bucket, sign = features.functional(word)
        values[bucket] += sign * coefficient
    return values


def validate_resume_sources(state):
    """A resumed worker must recheck every original scientific dependency."""
    assert state['original_source_pins'] == original.pins(), 'Original source dependency changed.'


def run(work, length, target, soft_cpu):
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    control_path = work / 'integer-projector-controls.json'
    control = json.loads(control_path.read_text())
    assert control['passed']
    for name, digest in control['source_sha256'].items():
        assert original.sha(original.ROOT / name) == digest
    source = work / f'pfaffian-identities-Y{length}-checkpoint.pkl.gz'
    source_features = work / f'identity-features-Y{length}.json'
    state_path = work / f'image-extension-Y{length}-checkpoint.pkl.gz'
    report_path = work / f'image-extension-Y{length}.json'
    cache = work / f'image-extension-Y{length}-rows'
    cache.mkdir(exist_ok=True)
    implementation = {str(Path(name).relative_to(original.ROOT)): original.sha(name)
                      for name in (__file__, features.__file__, integer_projector.__file__)}
    if state_path.exists():
        state = pickle.loads(gzip.decompress(state_path.read_bytes()))
        validate_resume_sources(state)
        assert state['implementation_sha256'] == implementation
        assert state['base_checkpoint_sha256'] == original.sha(source)
        assert state['base_feature_sha256'] == original.sha(source_features)
        assert state['target_rank'] == target
    else:
        base = pickle.loads(gzip.decompress(source.read_bytes()))
        assert base['source_pins'] == original.pins()
        base_features = json.loads(source_features.read_text())
        assert base_features['passed'] and base_features['feature_code_sha256'] == original.sha(features.__file__)
        recipes = [recipe for i in sorted(base['blocks']) for recipe in base['blocks'][i]['recipes']]
        assert base_features['recipe_sha256'] == [hashlib.sha256(json.dumps(recipe, sort_keys=True,
            separators=(',', ':')).encode()).hexdigest() for recipe in recipes]
        sources = []
        for block_id, entry in sorted(base['blocks'].items()):
            for index, recipe in enumerate(entry['recipes']):
                sources.append({'origin': 'base_checkpoint', 'block': block_id, 'row': index, 'recipe': recipe})
        state = {'schema': 'exact-pfaffian-Q0-image-extension-v1', 'length': length,
                 'weight': original.WEIGHT, 'target_rank': target,
                 'base_checkpoint_sha256': original.sha(source),
                 'base_feature_sha256': original.sha(source_features),
                 'implementation_sha256': implementation, 'original_source_pins': original.pins(),
                 'integer_projector_control_sha256': original.sha(control_path),
                 'sources': sources, 'features': base_features['rows'],
                 'base_count': len(sources), 'attempt_log': [], 'resource_attempts': [],
                 'blocks': {i: {k: entry[k] for k in ('skeleton', 'rng_state', 'attempts')}
                            for i, entry in base['blocks'].items()},
                 'base_block_counts': {i: len(entry['rows']) for i, entry in base['blocks'].items()}}
        del base, base_features
    space, selected = original.RowSpace(original.PRIME), []
    for i, row in enumerate(state['features']):
        if space.add({j: value for j, value in enumerate(row) if value}):
            selected.append(i)
    stable = original.blocks.dimensions(original.WEIGHT, length, length, original.native)
    finite = original.blocks.dimensions(original.WEIGHT, length, original.RANK, original.native)
    all_contents = defaultdict(list)
    for content in original.native.contents(original.WEIGHT, length):
        all_contents[original.blocks.content_skeleton(content)].append(content)
    eligible = [i for i, key in enumerate(sorted(stable))
                if state['base_block_counts'][i] < stable[key] - finite[key]]
    assert eligible or len(selected) == target
    rngs = {}
    for block_id in eligible:
        rng = random.Random(202612049000 + 1009 * length + 104729 * block_id)
        if state['blocks'][block_id]['rng_state'] is not None:
            rng.setstate(state['blocks'][block_id]['rng_state'])
        rngs[block_id] = rng
    stage_attempts = 0
    original.log('targeted_image_start', length=length, lower_rank=len(selected), target=target,
                 retained_sources=len(state['sources']), eligible_blocks=eligible)
    while len(selected) < target and time.process_time_ns() - cpu < soft_cpu * 1_000_000_000:
        block_id = eligible[len(state['attempt_log']) % len(eligible)]
        entry, rng = state['blocks'][block_id], rngs[block_id]
        contents = all_contents[entry['skeleton']]
        attempt = entry['attempts']
        letters = list(contents[attempt % len(contents)])
        rng.shuffle(letters)
        pattern = (attempt // len(contents)) % len(original.patterns(original.RANK, length))
        entry['attempts'] += 1
        entry['rng_state'] = rng.getstate()
        recipe = {'letters': [[a, b, list(theta)] for a, b, theta in letters],
                  'pattern': pattern, 'attempt': attempt}
        raw = original.relation(tuple(letters), original.RANK, pattern, original.canonical_literal)
        projected = integer_projector.highest(raw, original.WEIGHT)
        record = {'block': block_id, 'recipe': recipe, 'raw_terms': len(raw),
                  'projected_terms': len(projected), 'selected': False}
        del raw
        if projected:
            assert {original.blocks.skeleton(word) for word in projected} == {entry['skeleton']}
            image = original.q_literal(projected)
            values = feature_vector(image)
            record['image_terms'] = len(image)
            record['image_l1_norm'] = str(sum(abs(c) for c in image.values()))
            del image
            if space.add({j: value for j, value in enumerate(values) if value}):
                index = len(state['sources'])
                path = cache / f'row-{index:04d}.pkl.gz'
                original.checkpoint(path, projected)
                state['sources'].append({'origin': 'extension', 'block': block_id, 'recipe': recipe,
                    'row_file': str(path.relative_to(work)), 'row_sha256': original.sha(path)})
                state['features'].append(values)
                selected.append(index)
                record['selected'] = True
                record['source_index'] = index
        del projected
        state['attempt_log'].append(record)
        stage_attempts += 1
        if record['selected'] or stage_attempts % 10 == 0:
            original.checkpoint(state_path, state)
            original.log('targeted_image_progress', length=length, lower_rank=len(selected),
                target=target, stage_attempts=stage_attempts, accepted=record['selected'],
                cpu_seconds=(time.process_time_ns() - cpu) / 1_000_000_000,
                peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    matrix = nmod_mat([[state['features'][i][j] for j in space.pivots] for i in selected], original.PRIME)
    determinant = int(matrix.det()) if selected else 1
    assert determinant
    state['resource_attempts'].append({'cpu_ns': time.process_time_ns() - cpu,
        'wall_ns': time.monotonic_ns() - started,
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'stage_candidate_attempts': stage_attempts, 'lower_rank': len(selected)})
    state.update({'rank_lower_bound': len(selected), 'target_reached': len(selected) == target,
                  'minor': {'prime': original.PRIME, 'rows': selected, 'columns': space.pivots,
                            'determinant': determinant}})
    original.checkpoint(state_path, state)
    report = {key: value for key, value in state.items() if key != 'blocks'}
    report.update({'passed': True, 'all_literal_image_coefficients_used': True,
                   'feature_injectivity_assumed': False, 'performance_claim': False,
                   'cohomology_claim': False,
                   'checkpoint_sha256': original.sha(state_path),
                   'full_identity_dimension': sum(stable.values()) - sum(finite.values())})
    original.write_json(report_path, report)
    original.log('targeted_image_phase_complete', length=length, lower_rank=len(selected),
        target=target, target_reached=state['target_reached'], determinant=determinant,
        cpu_seconds=state['resource_attempts'][-1]['cpu_ns'] / 1_000_000_000)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--length', type=int, choices=(11, 12), required=True)
    parser.add_argument('--target', type=int, required=True)
    parser.add_argument('--soft-cpu', type=int, default=535)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024 ** 3, 3 * 1024 ** 3))
    run(args.work, args.length, args.target, args.soft_cpu)
