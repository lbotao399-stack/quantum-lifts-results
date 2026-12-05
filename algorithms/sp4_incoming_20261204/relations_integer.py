#!/usr/bin/env python3
"""Explicit integer-projector implementation override for the same recipes.

The original generator and all its archived checkpoint pins remain unchanged.
This wrapper records its own complete implementation override and every old
checkpoint hash. The original Fraction generator remains a valid mathematical
reproducer of exactly the same primitive identity polynomials.
"""
import argparse
import gzip
import json
from pathlib import Path
import pickle
import random
import resource
import time

import relations as original
import integer_projector


def validate(work):
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    checks = []
    zero_checked = False
    for length in (11, 12):
        path = work / f'pfaffian-identities-Y{length}-checkpoint.pkl.gz'
        state = pickle.loads(gzip.decompress(path.read_bytes()))
        assert state['source_pins'] == original.pins()
        for block_id, block in sorted(state['blocks'].items()):
            # Every stored recipe is rebuilt; no saved output substitutes for
            # the new projector's calculation.
            for index, (recipe, expected) in enumerate(zip(block['recipes'], block['rows'])):
                letters = tuple((a, b, tuple(theta)) for a, b, theta in recipe['letters'])
                raw = original.relation(letters, original.RANK, recipe['pattern'], original.canonical_literal)
                actual = integer_projector.highest(raw, original.WEIGHT)
                assert actual == expected
                checks.append({'length': length, 'block': block_id, 'row': index,
                               'raw_terms': len(raw), 'projected_terms': len(actual)})
                if index == 0:
                    assert original.highest(raw, original.WEIGHT) == actual
                    assert integer_projector.highest({w: -7 * c for w, c in raw.items()}, original.WEIGHT) == actual
            if not zero_checked:
                contents = [content for content in original.native.contents(original.WEIGHT, length)
                            if original.blocks.content_skeleton(content) == block['skeleton']]
                rng = random.Random(202612049000 + 1009 * length + 104729 * block_id)
                for attempt in range(100):
                    letters = list(contents[attempt % len(contents)])
                    rng.shuffle(letters)
                    pattern = (attempt // len(contents)) % len(original.patterns(original.RANK, length))
                    raw = original.relation(tuple(letters), original.RANK, pattern, original.canonical_literal)
                    if not raw:
                        continue
                    actual = integer_projector.highest(raw, original.WEIGHT)
                    if not actual:
                        assert not original.highest(raw, original.WEIGHT)
                        zero_checked = True
                        break
    assert zero_checked
    receipt = {'passed': True, 'field': 'Z', 'recipe_checks': len(checks), 'checks': checks,
               'nonempty_raw_zero_projection_control': zero_checked,
               'cpu_ns': time.process_time_ns() - cpu, 'wall_ns': time.monotonic_ns() - started,
               'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               'source_sha256': {str(p.relative_to(original.ROOT)): original.sha(p)
                                 for p in (Path(__file__), Path(integer_projector.__file__))},
               'performance_claim': False}
    original.write_json(work / 'integer-projector-controls.json', receipt)
    original.log('integer_projector_controls_passed', recipes=len(checks), zero_control=True,
                 cpu_seconds=receipt['cpu_ns'] / 1_000_000_000)


def run(work, length, soft_cpu):
    control = json.loads((work / 'integer-projector-controls.json').read_text())
    assert control['passed']
    for name, digest in control['source_sha256'].items():
        assert original.sha(original.ROOT / name) == digest
    checkpoint = work / f'pfaffian-identities-Y{length}-checkpoint.pkl.gz'
    before = original.sha(checkpoint) if checkpoint.exists() else None
    old_log = original.log
    original.highest = integer_projector.highest
    original.log = lambda stage, **data: old_log(stage, peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, **data)
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    original.generate(work, length, soft_cpu)
    receipts = work / f'projection-overrides-Y{length}.json'
    history = json.loads(receipts.read_text()) if receipts.exists() else []
    history.append({'method': 'exact_integer_root_projector_with_native_word_action_cache',
        'original_generator_sha256': original.sha(original.HERE / 'relations.py'),
        'override_sha256': control['source_sha256'], 'equivalence_control_sha256': original.sha(work / 'integer-projector-controls.json'),
        'input_checkpoint_sha256': before, 'output_checkpoint_sha256': original.sha(checkpoint),
        'cpu_ns': time.process_time_ns() - cpu, 'wall_ns': time.monotonic_ns() - started,
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'mathematical_output_change': False, 'performance_score_claim': False})
    original.write_json(receipts, history)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--length', type=int, choices=(11, 12))
    parser.add_argument('--validate', action='store_true')
    parser.add_argument('--soft-cpu', type=int, default=540)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024 ** 3, 3 * 1024 ** 3))
    if args.validate:
        validate(args.work)
    else:
        assert args.length is not None
        run(args.work, args.length, args.soft_cpu)
