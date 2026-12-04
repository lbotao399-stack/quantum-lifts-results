#!/usr/bin/env python3
"""Complete mixed-flavour Sp4 identities from literal polarized Pfaffians.

Constructs every highest-weight identity bank at the registered weight. All
native multigrades are retained; the differential is ranked in the full word
space, never by summing ranks of separately projected fermion blocks.
"""
from collections import Counter, defaultdict
import argparse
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
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'algorithms/native_solver_20261204'))
import sp3_native as native
import sp3_blocks as blocks
from sp3_verify import canonical_literal, q_literal, raising_literal
sys.path.insert(0, str(ROOT / 'algorithms/symplectic_relations_20261204'))
from generate import RowSpace
from pfaffian import patterns, relation
sys.path.insert(0, str(ROOT / 'algorithms/primitive_search_continuation_20261204'))
from general_highest_projector import highest
from project_parent_highest_weight import apply as flavour_action
from flint import nmod_mat

WEIGHT = (0, 0, 8, 3, 3)
RANK = 4
PRIME = 1000003


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pins():
    locations = [Path(__file__), HERE / 'PLAN.json', Path(native.__file__),
                 ROOT / 'algorithms/native_solver_20261204/sp3_blocks.py',
                 ROOT / 'algorithms/native_solver_20261204/sp3_verify.py',
                 ROOT / 'algorithms/symplectic_relations_20261204/pfaffian.py',
                 ROOT / 'algorithms/symplectic_relations_20261204/generate.py',
                 ROOT / 'algorithms/primitive_search_continuation_20261204/general_highest_projector.py',
                 ROOT / 'algorithms/primitive_search_continuation_20261204/project_parent_highest_weight.py']
    return {str(path.relative_to(ROOT)): sha(path) for path in locations}


def atomic(path, raw):
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_bytes(raw)
    temporary.replace(path)


def checkpoint(path, data):
    atomic(path, gzip.compress(pickle.dumps(data, protocol=5), mtime=0))


def write_json(path, data):
    raw = (json.dumps(data, sort_keys=True, separators=(',', ':')) + '\n').encode()
    atomic(path, gzip.compress(raw, mtime=0) if path.suffix == '.gz' else raw)


def log(stage, **data):
    print(json.dumps({'stage': stage, **data}), flush=True)


def minor(rows, selected_rows, words):
    matrix = nmod_mat([[rows[i].get(word, 0) for word in words]
                       for i in selected_rows], PRIME)
    determinant = int(matrix.det()) if words else 1
    assert determinant
    return {'prime': PRIME, 'determinant': determinant,
            'rows': selected_rows, 'coordinate_words': [native.encoded(word) for word in words]}


def generate(work, length, soft_cpu):
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    source_pins = pins()
    final = work / f'pfaffian-identities-Y{length}.json.gz'
    state_path = work / f'pfaffian-identities-Y{length}-checkpoint.pkl.gz'
    if final.exists():
        data = json.loads(gzip.decompress(final.read_bytes()))
        assert data['source_pins'] == source_pins and data['passed']
        log('retained_complete_identity_bank', length=length, count=data['generated_relation_dimension'])
        return
    stable = blocks.dimensions(WEIGHT, length, length, native)
    finite = blocks.dimensions(WEIGHT, length, RANK, native)
    all_contents = defaultdict(list)
    for content in native.contents(WEIGHT, length):
        all_contents[blocks.content_skeleton(content)].append(content)
    required_total = sum(stable.values()) - sum(finite.values())
    if state_path.exists():
        state = pickle.loads(gzip.decompress(state_path.read_bytes()))
        assert state['source_pins'] == source_pins
        assert state['weight'] == WEIGHT and state['length'] == length
        assert state['required_total'] == required_total
    else:
        state = {'source_pins': source_pins, 'weight': WEIGHT, 'length': length,
                 'required_total': required_total, 'blocks': {}, 'cpu_ns_by_attempt': []}
    log('complete_character_inventory', length=length, formal=sum(stable.values()),
        finite=sum(finite.values()), identities=required_total)
    for block_id, key in enumerate(sorted(stable)):
        required = stable[key] - finite[key]
        assert required >= 0
        entry = state['blocks'].setdefault(block_id, {'rows': [], 'recipes': [], 'attempts': 0,
            'zero': 0, 'dependent': 0, 'rng_state': None, 'skeleton': key})
        space = RowSpace(PRIME)
        for row in entry['rows']:
            assert space.add(row)
        rng = random.Random(202612049000 + 1009 * length + 104729 * block_id)
        if entry['rng_state'] is not None:
            rng.setstate(entry['rng_state'])
        contents = all_contents[key]
        allowed = len(patterns(RANK, length))
        log('identity_block', length=length, block=block_id, required=required,
            retained=len(entry['rows']), contents=len(contents))
        while len(entry['rows']) < required:
            elapsed_cpu = (time.process_time_ns() - cpu) / 1_000_000_000
            if elapsed_cpu >= soft_cpu:
                entry['rng_state'] = rng.getstate()
                state['cpu_ns_by_attempt'].append(time.process_time_ns() - cpu)
                checkpoint(state_path, state)
                log('bounded_stop', length=length, block=block_id, rank=len(entry['rows']),
                    required=required, cpu_seconds=elapsed_cpu, checkpoint_sha256=sha(state_path))
                return
            attempt = entry['attempts']
            letters = list(contents[attempt % len(contents)])
            rng.shuffle(letters)
            pattern = (attempt // len(contents)) % allowed
            entry['attempts'] += 1
            raw = relation(tuple(letters), RANK, pattern, canonical_literal)
            projected = highest(raw, WEIGHT)
            if not projected:
                entry['zero'] += 1
            else:
                assert {blocks.skeleton(word) for word in projected} == {key}
                if not space.add(projected):
                    entry['dependent'] += 1
                else:
                    entry['rows'].append(projected)
                    entry['recipes'].append({'letters': [[a, b, list(theta)] for a, b, theta in letters],
                                             'pattern': pattern, 'attempt': attempt})
                    if len(entry['rows']) % 10 == 0 or len(entry['rows']) == required:
                        entry['rng_state'] = rng.getstate()
                        checkpoint(state_path, state)
                        log('identity_progress', length=length, block=block_id,
                            rank=len(entry['rows']), required=required, attempts=entry['attempts'],
                            cpu_seconds=(time.process_time_ns() - cpu) / 1_000_000_000)
        entry['rng_state'] = rng.getstate()
        entry['minor'] = minor(entry['rows'], list(range(required)), space.pivots)
        checkpoint(state_path, state)
    state['cpu_ns_by_attempt'].append(time.process_time_ns() - cpu)
    all_rows = [row for i in sorted(state['blocks']) for row in state['blocks'][i]['rows']]
    assert len(all_rows) == required_total
    records = []
    offset = 0
    for i, key in enumerate(sorted(stable)):
        entry = state['blocks'][i]
        records.append({'skeleton': key, 'formal_dimension': stable[key], 'finite_dimension': finite[key],
                        'relation_dimension': len(entry['rows']), 'first_relation': offset,
                        'attempts': entry['attempts'], 'zero_attempts': entry['zero'],
                        'dependent_attempts': entry['dependent'], 'minor': entry['minor']})
        offset += len(entry['rows'])
    result = {'schema': 'complete-mixed-flavour-symplectic-pfaffian-identities-v1',
              'passed': True, 'rank': RANK, 'weight': WEIGHT, 'length': length,
              'formal_dimension': sum(stable.values()), 'native_dimension': sum(finite.values()),
              'generated_relation_dimension': len(all_rows), 'blocks': records,
              'relations': native.export_rows(all_rows),
              'recipes': [recipe for i in sorted(state['blocks']) for recipe in state['blocks'][i]['recipes']],
              'source_pins': source_pins, 'cpu_ns_by_attempt': state['cpu_ns_by_attempt'],
              'current_attempt_wall_ns': time.monotonic_ns() - started,
              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'proof': 'Every row is a highest-weight component of a literal symplectic Pfaffian rank identity. Actual native-coordinate minors saturate each independently computed stable-minus-finite character dimension.',
              'cohomology_claim': False}
    write_json(final, result)
    checkpoint(state_path, state)
    log('complete_identity_bank', length=length, count=len(all_rows), bytes=final.stat().st_size,
        sha256=sha(final), cpu_seconds=(time.process_time_ns() - cpu) / 1_000_000_000)


def decode_exported_rows(rows):
    """Decode the coefficient-first native.export_rows serialization contract."""
    return [{native.decoded(word): int(coefficient) for coefficient, word in row}
            for row in rows]


def differential(work, length, soft_cpu):
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    source = work / f'pfaffian-identities-Y{length}.json.gz'
    data = json.loads(gzip.decompress(source.read_bytes()))
    assert data['passed'] and data['source_pins'] == pins()
    rows = decode_exported_rows(data['relations'])
    images, selected, image_space = [], [], RowSpace(PRIME)
    for i, row in enumerate(rows):
        # Literal independent Taylor splitting, with full mixed-degree image.
        image = q_literal(row)
        assert not q_literal(image)
        images.append(image)
        if image_space.add(image):
            selected.append(i)
        if (i + 1) % 20 == 0 or i + 1 == len(rows):
            log('identity_differential', length=length, done=i + 1, total=len(rows),
                image_rank_lower_bound=len(selected),
                cpu_seconds=(time.process_time_ns() - cpu) / 1_000_000_000)
    certificate = minor(images, selected, image_space.pivots)
    result = {'schema': 'complete-identity-differential-native-minor-v1',
              'passed': True, 'length': length, 'weight': WEIGHT, 'rank': RANK,
              'source_identity_dimension': len(rows), 'complete_action_columns': len(images),
              'rational_rank_lower_bound': len(selected), 'nilpotence_all_columns': True,
              'minor': certificate, 'images': native.export_rows(images),
              'identity_bank_sha256': sha(source), 'source_pins': pins(),
              'cpu_ns': time.process_time_ns() - cpu,
              'wall_ns': time.monotonic_ns() - started,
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
    parser.add_argument('--action', choices=('generate', 'differential'), default='generate')
    parser.add_argument('--soft-cpu', type=int, default=540)
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024 ** 3, 3 * 1024 ** 3))
    (generate if args.action == 'generate' else differential)(args.work, args.length, args.soft_cpu)
