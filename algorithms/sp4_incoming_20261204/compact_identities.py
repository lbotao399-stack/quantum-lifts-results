#!/usr/bin/env python3
"""Lossless scientific recipe checkpoints for the bounded identity work.

`pack` records every accepted polynomial's sorted integer-coefficient digest,
its full literal Q0 image digest and all integer functionals. `replay` rebuilds
the polynomials, checks every digest and functional, and writes resumable
per-row caches. Pickle byte identity is not a scientific invariant; coefficient
identity is checked before any current-version generator state is emitted.
"""
import argparse
from collections import defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import pickle
import resource
import time

import relations as original
import identity_features as features
import integer_projector


def digest(row):
    result = hashlib.sha256(b'Sp4-incoming-sorted-integer-polynomial-v1\n')
    for word, coefficient in sorted(row.items()):
        result.update(json.dumps([str(coefficient), original.native.encoded(word)],
                                 separators=(',', ':')).encode() + b'\n')
    return result.hexdigest()


def vector(row):
    values = [0] * features.BUCKETS
    for word, coefficient in row.items():
        bucket, sign = features.functional(word)
        values[bucket] += sign * coefficient
    return values


def validate_historical_pins(expected):
    """Recognize only the explicitly archived pre-repair constructor version."""
    used = {}
    for name, value in expected.items():
        path = original.ROOT / name
        if original.sha(path) == value:
            used[name] = 'current'
            continue
        assert name == 'algorithms/sp4_incoming_20261204/relations.py'
        archived = original.HERE / 'source_snapshots/relations_v1.py'
        assert archived.exists() and original.sha(archived) == value
        used[name] = str(archived.relative_to(original.ROOT))
    return used


def pack(work, output, length):
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    base_path = work / f'pfaffian-identities-Y{length}-checkpoint.pkl.gz'
    base = pickle.loads(gzip.decompress(base_path.read_bytes()))
    resolved_pins = validate_historical_pins(base['source_pins'])
    records, rows = [], []
    for block_id, block in sorted(base['blocks'].items()):
        for index, (recipe, row) in enumerate(zip(block['recipes'], block['rows'])):
            records.append({'block': block_id, 'base_row': index, 'origin': 'base', 'recipe': recipe})
            rows.append(row)
    base_count = len(records)
    extension_path = work / f'image-extension-Y{length}-checkpoint.pkl.gz'
    extension = pickle.loads(gzip.decompress(extension_path.read_bytes())) if extension_path.exists() else None
    if extension is not None:
        assert extension['base_checkpoint_sha256'] == original.sha(base_path)
        for source in extension['sources'][base_count:]:
            path = work / source['row_file']
            assert original.sha(path) == source['row_sha256']
            records.append({'block': source['block'], 'origin': 'extension', 'recipe': source['recipe']})
            rows.append(pickle.loads(gzip.decompress(path.read_bytes())))
    feature_path = work / f'identity-features-Y{length}.json'
    previous = json.loads(feature_path.read_text()) if feature_path.exists() else None
    expected_features = extension['features'][:] if extension is not None else (previous['rows'][:] if previous is not None else [])
    screen = None
    if length == 11 and (work / 'long-path-screen-result.json').exists():
        screen = json.loads((work / 'long-path-screen-result.json').read_text())
        registration = json.loads((work / 'long-path-screen-plan.json').read_text())
        assert screen['passed'] and screen['plan_sha256'] == original.sha(work / 'long-path-screen-plan.json')
        for item in screen['outcomes']:
            if 'retained_row_file' not in item:
                continue
            path = work / item['retained_row_file']
            assert original.sha(path) == item['row_file_sha256']
            record = {'block': 1, 'origin': 'deterministic_support_screen',
                      'recipe': registration['recipes'][item['recipe_index']]}
            records.append(record)
            rows.append(pickle.loads(gzip.decompress(path.read_bytes())))
            expected_features.append(screen['Q0_image_features'][screen['initial_source_count'] + item['recipe_index']])
    target = output / f'identities-Y{length}.json.gz'
    if target.exists():
        result = json.loads(gzip.decompress(target.read_bytes()))
        assert result['base_checkpoint_sha256'] == original.sha(base_path)
        assert result['available_source_rows'] == len(rows)
        assert result['pack_code_sha256'] == original.sha(__file__)
    else:
        result = {'schema': 'exact-Sp4-identity-recipe-checkpoint-v1', 'length': length,
                  'rank': 4, 'weight': original.WEIGHT, 'available_source_rows': len(rows),
                  'base_source_rows': base_count, 'required_identity_dimension': base['required_total'],
                  'base_checkpoint_sha256': original.sha(base_path),
                  'executed_source_pins': base['source_pins'], 'resolved_historical_pins': resolved_pins,
                  'pack_code_sha256': original.sha(__file__), 'rows': [], 'resource_attempts': [],
                  'base_generator_metadata': {k: v for k, v in base.items() if k != 'blocks'},
                  'base_blocks': {i: {k: v for k, v in block.items() if k not in ('rows', 'recipes')}
                                  for i, block in base['blocks'].items()},
                  'normalization': 'The existing highest projector returns the primitive integer polynomial; the coefficient of its lexicographically first nonzero native word is positive. Q0 images retain their exact inherited coefficients.',
                  'digest_format': 'SHA256 of ASCII header Sp4-incoming-sorted-integer-polynomial-v1 followed by LF, then each native word in tuple lexicographic order encoded as compact JSON [decimal_coefficient_string,native_encoded_word] followed by LF.',
                  'feature_map': {'buckets': features.BUCKETS, 'domain_hex': features.DOMAIN.hex(),
                                  'code_sha256': original.sha(features.__file__)},
                  'feature_injectivity_assumed': False, 'cohomology_claim': False}
        if extension is not None:
            result['extension_metadata'] = {k: v for k, v in extension.items()
                                            if k not in ('features', 'sources')}
            result['extension_checkpoint_sha256'] = original.sha(extension_path)
        if screen is not None:
            result['deterministic_screen'] = {'plan_sha256': screen['plan_sha256'],
                'result_sha256': original.sha(work / 'long-path-screen-result.json'),
                'source_union_rank_lower_bound': screen['source_union_rank_lower_bound'],
                'Q0_image_rank_lower_bound': screen['Q0_image_rank_lower_bound']}
    for i in range(len(result['rows']), len(rows)):
        if time.process_time_ns() - cpu >= 520_000_000_000:
            break
        row = rows[i]
        image = original.q_literal(row)
        values = vector(image)
        if expected_features:
            assert values == expected_features[i]
        record = {**records[i], 'source_terms': len(row), 'source_polynomial_sha256': digest(row),
                  'Q0_image_terms': len(image), 'Q0_image_sha256': digest(image),
                  'Q0_image_feature_vector': values}
        result['rows'].append(record)
        del image
        if (i + 1) % 10 == 0 or i + 1 == len(rows):
            original.write_json(target, result)
            original.log('packed_identity_rows', length=length, done=i + 1, total=len(rows),
                         cpu_seconds=(time.process_time_ns() - cpu) / 1_000_000_000)
    result['passed'] = len(result['rows']) == len(rows)
    result['identity_bank_complete'] = len(rows) == base['required_total']
    result['resource_attempts'].append({'cpu_ns': time.process_time_ns() - cpu,
        'wall_ns': time.monotonic_ns() - started,
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
    original.write_json(target, result)
    original.log('compact_identity_checkpoint', length=length, rows=len(result['rows']),
        passed=result['passed'], bytes=target.stat().st_size, sha256=original.sha(target))


def tuples(value):
    return tuple(tuples(x) if isinstance(x, list) else x for x in value)


def replay(source, work, length, limit):
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    packet_path = source / f'identities-Y{length}.json.gz'
    packet = json.loads(gzip.decompress(packet_path.read_bytes()))
    assert packet['passed']
    validate_historical_pins(packet['executed_source_pins'])
    assert packet['feature_map']['code_sha256'] == original.sha(features.__file__)
    cache = work / f'replayed-identities-Y{length}'
    cache.mkdir(parents=True, exist_ok=True)
    receipt_path = work / f'replayed-identities-Y{length}.json'
    result = json.loads(receipt_path.read_text()) if receipt_path.exists() else {
        'packet_sha256': original.sha(packet_path), 'rows': [], 'resource_attempts': []}
    assert result['packet_sha256'] == original.sha(packet_path)
    count = 0
    for i, record in enumerate(packet['rows']):
        path = cache / f'row-{i:04d}.pkl.gz'
        if i < len(result['rows']):
            assert original.sha(path) == result['rows'][i]['pickle_sha256']
            continue
        if count >= limit or time.process_time_ns() - cpu >= 520_000_000_000:
            break
        recipe = record['recipe']
        letters = tuple((a, b, tuple(theta)) for a, b, theta in recipe['letters'])
        raw = original.relation(letters, 4, recipe['pattern'], original.canonical_literal)
        row = integer_projector.highest(raw, tuple(packet['weight']))
        assert digest(row) == record['source_polynomial_sha256']
        image = original.q_literal(row)
        assert digest(image) == record['Q0_image_sha256']
        assert vector(image) == record['Q0_image_feature_vector']
        original.checkpoint(path, row)
        result['rows'].append({'row': i, 'pickle_sha256': original.sha(path),
            'source_polynomial_sha256': digest(row), 'literal_Q0_image_sha256': digest(image)})
        count += 1
        original.write_json(receipt_path, result)
        original.log('replayed_identity', length=length, row=i,
            cpu_seconds=(time.process_time_ns() - cpu) / 1_000_000_000)
    result['complete'] = len(result['rows']) == len(packet['rows'])
    if result['complete']:
        # All coefficients have been checked before current source pins replace
        # historical container hashes in the newly materialized state.
        state = packet['base_generator_metadata']
        state['source_pins'] = original.pins()
        state['weight'] = tuple(packet['weight'])
        state['blocks'] = {}
        for key, metadata in packet['base_blocks'].items():
            block_id = int(key)
            block = dict(metadata)
            block['skeleton'] = tuples(block['skeleton'])
            block['rng_state'] = tuples(block['rng_state']) if block['rng_state'] is not None else None
            block['rows'], block['recipes'] = [], []
            state['blocks'][block_id] = block
        for i, record in enumerate(packet['rows']):
            block = state['blocks'][record['block']]
            block['rows'].append(pickle.loads(gzip.decompress((cache / f'row-{i:04d}.pkl.gz').read_bytes())))
            block['recipes'].append(record['recipe'])
        if 'extension_metadata' in packet:
            for key, metadata in packet['extension_metadata']['blocks'].items():
                block = state['blocks'][int(key)]
                block['attempts'] = metadata['attempts']
                block['rng_state'] = tuples(metadata['rng_state'])
                block.pop('minor', None)
        state['historical_recipe_packet_sha256'] = original.sha(packet_path)
        state['selection_history'] = {
            'extension': packet.get('extension_metadata'),
            'deterministic_screen': packet.get('deterministic_screen')}
        destination = work / f'pfaffian-identities-Y{length}-checkpoint.pkl.gz'
        original.checkpoint(destination, state)
        result['materialized_checkpoint_sha256'] = original.sha(destination)
        result['materialized_source_pins'] = original.pins()
        result['migration'] = 'Every integer source coefficient and full literal image hash was verified before materializing the equivalent current-version checkpoint; historical serialized hashes remain in the source packet.'
    result['resource_attempts'].append({'cpu_ns': time.process_time_ns() - cpu,
        'wall_ns': time.monotonic_ns() - started,
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
    original.write_json(receipt_path, result)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('pack', 'replay'))
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--packet', type=Path, required=True)
    parser.add_argument('--length', type=int, choices=(10, 11, 12), required=True)
    parser.add_argument('--limit', type=int, default=1000000)
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    args.packet.mkdir(parents=True, exist_ok=True)
    resource.setrlimit(resource.RLIMIT_CPU, (600, 610))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024 ** 3, 3 * 1024 ** 3))
    if args.action == 'pack':
        pack(args.work, args.packet, args.length)
    else:
        replay(args.packet, args.work, args.length, args.limit)
