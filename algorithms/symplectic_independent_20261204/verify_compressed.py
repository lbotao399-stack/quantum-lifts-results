#!/usr/bin/env python3
"""Independent complete compressed symplectic quotient verification.

No production algebra is imported. Every kernel direction and every identity
image remains present in rational identity-basis coordinates. Only the final
class is expanded. An optional hash-pinned prior independent formal receipt
avoids repeating an already verified complete formal complex.
"""
import argparse
from collections import Counter
from fractions import Fraction
import gc
import json
from pathlib import Path
import resource
import time

import characters
from characters import dimension
from verify import act, canonical_product, canonical_trace, load
from verify_quotient import (add, differential, free_action, inventory,
                             letter_action, linear_combination, modular_rank,
                             read_pickle, sha, word_action)


def pairing(functional, row):
    return sum(value * functional.get(index, 0) for index, value in row.items())


def read_relations(path, pools):
    """Intern repeated immutable native coordinates while decoding JSON."""
    record = load(path)
    metadata = {name: record[name] for name in (
        'rank', 'length', 'weight', 'native_dimension', 'formal_dimension')}
    letters, traces, words = pools
    rows = []
    for row in record['relations']:
        decoded = {}
        for coefficient, encoded_word in row:
            native_traces = []
            for encoded_trace in encoded_word:
                native_letters = []
                for plus, minus, theta in encoded_trace:
                    key = (plus, minus, tuple(theta))
                    native_letters.append(letters.setdefault(key, key))
                key = tuple(native_letters)
                native_traces.append(traces.setdefault(key, key))
            key = tuple(native_traces)
            key = words.setdefault(key, key)
            coefficient = Fraction(coefficient)
            decoded[key] = coefficient.numerator if coefficient.denominator == 1 else coefficient
        rows.append(decoded)
    return metadata, rows


def clear_algebra_caches():
    canonical_product.cache_clear()
    canonical_trace.cache_clear()
    word_action.cache_clear()
    inventory.cache_clear()
    for value in vars(characters).values():
        if hasattr(value, 'cache_clear'):
            value.cache_clear()
    gc.collect()


def valid_indices(rows, width):
    assert all(type(index) is int and 0 <= index < width for row in rows for index in row)


def run(directory, packet_path, output, centre, formal_receipt=None, expanded=None):
    started = time.monotonic()
    formal_source_snapshot = None
    pools = ({}, {}, {})
    source_data, sources = read_relations(directory / f'identities-{centre}.json.gz', pools)
    target_data, targets = read_relations(directory / f'identities-{centre + 1}.json.gz', pools)
    del pools
    rank, weight = source_data['rank'], tuple(source_data['weight'])
    assert source_data['length'] == centre and target_data['length'] == centre + 1
    assert target_data['rank'] == rank and tuple(target_data['weight']) == weight
    lengths = (centre - 1, centre, centre + 1)
    formal_paths = {length: directory / 'formal' / f'formal-Y{length}.pkl.gz'
                    for length in lengths}
    formal = {length: read_pickle(path) for length, path in formal_paths.items()}
    packet = read_pickle(packet_path)
    projection_path = directory / 'quotient' / 'identity-projection.pkl.gz'
    packet_inputs = [directory / f'identities-{centre}.json.gz',
                     directory / f'identities-{centre + 1}.json.gz', formal_paths[centre]]
    assert set(packet['input_sha256'].values()) == {sha(path) for path in packet_inputs}
    assert packet['result']['group'] == f'Sp({rank})'
    assert packet['result']['weight'] == list(weight)
    assert packet['result']['centre_length'] == centre

    if formal_receipt is not None:
        receipt = json.loads(formal_receipt.read_text())
        assert receipt['passed'] and receipt['stable_middle_cohomology_dimension'] == 0
        for length, path in formal_paths.items():
            assert receipt['all_input_sha256'][str(path.relative_to(directory))] == sha(path)
        for name, digest in receipt['independent_support_code_sha256'].items():
            assert digest == sha(Path(__file__).with_name(name))
        verifier = ('verify_compressed.py' if receipt.get('verification_kind') == 'complete_formal_complex'
                    else 'verify_quotient.py')
        if receipt['verifier_sha256'] != sha(Path(__file__).with_name(verifier)):
            assert verifier == 'verify_compressed.py'
            formal_source_snapshot = Path(__file__).parent / 'source_snapshots/verify_compressed_augmented.py'
            assert receipt['verifier_sha256'] == sha(formal_source_snapshot)
        dims = {length: receipt['all_formal_basis_rows_independently_complete'][str(length)]
                for length in lengths}
        incoming = receipt['stable_incoming_rank_over_Q']
        outgoing = receipt['stable_outgoing_rank_over_Q']
        images = {length: formal[length]['images'] for length in lengths[:-1]}
    else:
        alphabet = {letter for data in formal.values() for row in data['rows']
                    for words in row for trace in words for letter in trace}
        for letter in alphabet:
            squared = Counter()
            for coefficient, left, right in letter_action(letter):
                for word, value in free_action((left, right)).items():
                    squared[word] += coefficient * value
            assert not any(squared.values())
        dims, images = {}, {}
        for length, data in formal.items():
            stable, _ = dimension(length, weight, length)
            finite, _ = dimension(rank, weight, length)
            dims[length] = {'stable': stable, 'finite': finite}
            assert len(data['rows']) == stable
            for word in {word for row in data['rows'] for word in row}:
                assert inventory(word) == (length, weight)
                assert canonical_product(word) == (1, word)
            assert all(not act(row, True) for row in data['rows'])
            basis_rank, _ = modular_rank(data['rows'])
            assert basis_rank == stable
            print('complete_basis', length, stable, finite, time.monotonic() - started, flush=True)
            clear_algebra_caches()
        for length in lengths[:-1]:
            assert len(formal[length]['rows']) == len(formal[length]['images'])
            images[length] = []
            for index, (row, stored) in enumerate(zip(formal[length]['rows'], formal[length]['images'])):
                value = differential(row)
                assert value == stored, ('differential mismatch', length, index)
                images[length].append(stored)
            print('complete_differential', length, len(images[length]), time.monotonic() - started, flush=True)
            clear_algebra_caches()
        incoming, _ = modular_rank(images[centre - 1])
        outgoing, _ = modular_rank(images[centre])
    assert incoming + outgoing == dims[centre]['stable']
    formal_checkpoint = {
        'passed': True, 'verification_kind': 'complete_formal_complex',
        'group': f'Sp({rank})', 'centre_length': centre, 'weight': weight,
        'verifier_sha256': sha(Path(__file__)),
        'all_input_sha256': {str(path.relative_to(directory)): sha(path) for path in formal_paths.values()},
        'independent_support_code_sha256': {name: sha(Path(__file__).with_name(name))
                                           for name in ('verify.py', 'characters.py', 'verify_quotient.py')},
        'all_formal_basis_rows_independently_complete': dims,
        'stable_middle_cohomology_dimension': 0,
        'stable_incoming_rank_over_Q': incoming,
        'stable_outgoing_rank_over_Q': outgoing,
        'complete_native_differential_rows': {length: len(images[length]) for length in lengths[:-1]},
        'scope': 'Complete formal complex only; no finite quotient conclusion in this checkpoint.'}
    if formal_receipt is not None:
        assert formal_receipt.resolve() != output.with_name(output.stem + '-formal.json').resolve()
        formal_checkpoint['upstream_independent_formal_receipt'] = str(formal_receipt)
        formal_checkpoint['upstream_independent_formal_receipt_sha256'] = sha(formal_receipt)
        formal_checkpoint['upstream_formal_verifier_sha256'] = receipt['verifier_sha256']
    output.parent.mkdir(parents=True, exist_ok=True)
    output.with_name(output.stem + '-formal.json').write_text(json.dumps(formal_checkpoint, indent=2) + '\n')
    formal = {centre: formal[centre]}
    images = {centre: images[centre]}
    data = None
    clear_algebra_caches()
    for length, rows in ((centre, sources), (centre + 1, targets)):
        assert len(rows) == dims[length]['stable'] - dims[length]['finite']
        assert all(not act(row, True) for row in rows)
        assert all(inventory(word) == (length, weight) for row in rows for word in row)
    print('complete_stable_ranks', incoming, outgoing, time.monotonic() - started, flush=True)

    projection = read_pickle(projection_path)
    assert len(projection['residuals']) == len(projection['preimages']) == len(targets)
    valid_indices(projection['preimages'], len(formal[centre]['rows']))
    for index, (target, residual, preimage) in enumerate(zip(
            targets, projection['residuals'], projection['preimages'])):
        assert target == add(linear_combination(images[centre], preimage), residual), (
            'projection mismatch', index)
        if index % 50 == 0:
            print('exact_projection', index + 1, time.monotonic() - started, flush=True)
    complete_kernel = packet['complete_kernel']
    valid_indices(complete_kernel, len(targets))
    independent_kernel_rank, _ = modular_rank(complete_kernel)
    assert independent_kernel_rank == len(complete_kernel)
    for coefficients in complete_kernel:
        assert not linear_combination(projection['residuals'], coefficients)
    rank_path = directory / 'formal' / f'formal-rank-Y{centre}.json'
    rank_record = json.loads(rank_path.read_text())
    assert rank_record['source_sha256'] == sha(formal_paths[centre])
    image_words = sorted({word for row in images[centre] for word in row})
    assert len(image_words) == rank_record['complete_target_word_count']
    assert all(type(index) is int and 0 <= index < len(image_words)
               for index in rank_record['columns'])
    pivot_words = {image_words[index] for index in rank_record['columns']}
    assert len(pivot_words) == outgoing
    restricted_images = [{word: value for word, value in row.items() if word in pivot_words}
                         for row in images[centre]]
    pivot_rank, _ = modular_rank(restricted_images)
    assert pivot_rank == outgoing
    assert all(not any(value for word, value in row.items() if word in pivot_words)
               for row in projection['residuals'])
    residual_rank, _ = modular_rank(projection['residuals'])
    assert residual_rank + len(complete_kernel) == len(targets)
    # The pivot-coordinate map is injective on im(Q). Every residual has
    # zero pivot coordinates, so its span meets im(Q) only in zero. The
    # independently ranked residual map therefore adds its rank directly.
    joint_rank = outgoing + residual_rank
    assert outgoing + len(targets) - joint_rank == len(complete_kernel)
    print('complete_intersection', len(complete_kernel), joint_rank, time.monotonic() - started, flush=True)

    coordinates = packet['complete_source_image_coordinates']
    assert len(coordinates) == len(sources)
    valid_indices(coordinates, len(targets))
    source_image_pairings = []
    for index, (source, coefficients) in enumerate(zip(sources, coordinates)):
        image = differential(source)
        assert image == linear_combination(targets, coefficients), ('identity image', index)
        assert not linear_combination(projection['residuals'], coefficients)
        source_image_pairings.append([pairing(dual, image) for dual in packet['trace_duals']])
        if index % 25 == 24:
            clear_algebra_caches()
            print('exact_identity_images', index + 1, time.monotonic() - started, flush=True)
    image_rank, _ = modular_rank(coordinates)
    selected = packet['selected_kernel_indices']
    assert len(selected) == len(set(selected))
    assert all(type(index) is int and 0 <= index < len(complete_kernel) for index in selected)
    assert len(selected) == len(packet['cycles']) == len(packet['defects'])
    assert len(selected) == len(packet['source_preimage_coefficients'])
    assert len(selected) == len(packet['identity_coordinate_duals']) == len(packet['trace_duals'])
    assert image_rank + len(selected) == len(complete_kernel)
    valid_indices(packet['source_preimage_coefficients'], len(formal[centre]['rows']))
    valid_indices(packet['identity_coordinate_duals'], len(targets))
    decisive = [complete_kernel[index] for index in selected]
    for index, (coefficients, preimage, cycle, defect) in enumerate(zip(
            decisive, packet['source_preimage_coefficients'], packet['cycles'], packet['defects'])):
        assert preimage == linear_combination(projection['preimages'], coefficients)
        assert cycle == linear_combination(formal[centre]['rows'], preimage)
        assert defect == linear_combination(targets, coefficients)
        assert differential(cycle) == defect
        assert not act(cycle, True)
        assert all(inventory(word) == (centre, weight) for word in cycle)
    for index, (coordinate_dual, trace_dual) in enumerate(zip(
            packet['identity_coordinate_duals'], packet['trace_duals'])):
        assert all(pairing(coordinate_dual, row) == 0 for row in coordinates)
        assert [pairing(coordinate_dual, row) for row in decisive] == [
            int(index == other) for other in range(len(selected))]
        assert [pairing(trace_dual, row) for row in targets] == [
            coordinate_dual.get(other, 0) for other in range(len(targets))]
        assert all(pairings[index] == 0 for pairings in source_image_pairings)
        assert [pairing(trace_dual, row) for row in packet['defects']] == [
            int(index == other) for other in range(len(selected))]
    print('complete_quotient', len(complete_kernel), image_rank, len(selected),
          time.monotonic() - started, flush=True)
    expanded_equivalent = None
    if expanded is not None:
        intersection = read_pickle(expanded / 'identity-intersection.pkl.gz')
        certificate = read_pickle(expanded / 'cohomology-certificate.pkl.gz')
        assert complete_kernel == intersection['coefficients']
        assert selected == certificate['chosen_indices']
        assert packet['cycles'] == certificate['cycles']
        assert packet['defects'] == [intersection['defects'][index] for index in selected]
        expanded_equivalent = True
    input_paths = packet_inputs + [formal_paths[centre - 1], formal_paths[centre + 1],
                                  projection_path, packet_path, rank_path]
    if formal_receipt is not None:
        input_paths.append(formal_receipt)
    if formal_source_snapshot is not None:
        input_paths.append(formal_source_snapshot)
    if expanded is not None:
        input_paths.extend(expanded / name for name in (
            'identity-intersection.pkl.gz', 'cohomology-certificate.pkl.gz'))
    result = {
        'passed': True, 'group': f'Sp({rank})', 'weight': weight, 'centre_length': centre,
        'verifier_sha256': sha(Path(__file__)),
        'support_sha256': {name: sha(Path(__file__).with_name(name)) for name in (
            'verify.py', 'characters.py', 'verify_quotient.py')},
        'input_sha256': {str(path): sha(path) for path in input_paths},
        'all_formal_dimensions': dims, 'stable_incoming_rank_over_Q': incoming,
        'stable_outgoing_rank_over_Q': outgoing, 'stable_middle_cohomology': 0,
        'reused_hash_pinned_independent_formal_receipt': formal_receipt is not None,
        'all_exact_projection_identities_verified': len(targets),
        'independent_augmented_outgoing_rank_mod_1000003': joint_rank,
        'augmented_rank_method': 'Independently ranked outgoing pivot coordinates and residuals with exact disjointness.',
        'outgoing_pivot_coordinate_rank_mod_1000003': pivot_rank,
        'projection_residual_rank_mod_1000003': residual_rank,
        'all_residual_pivot_coordinates_exactly_zero': True,
        'complete_intersection_dimension_over_Q': len(complete_kernel),
        'all_kernel_coordinate_rows_verified': len(complete_kernel),
        'all_homogeneous_identity_image_rows_verified': len(coordinates),
        'exact_identity_image_rank_over_Q': image_rank,
        'complete_finite_cohomology_dimension_over_Q': len(selected),
        'cycle_terms': list(map(len, packet['cycles'])),
        'defect_terms': list(map(len, packet['defects'])),
        'both_dual_forms_verified_on_every_identity_and_class': True,
        'identical_to_full_expanded_kernel_and_class': expanded_equivalent,
        'scope': 'Complete classical quotient. No primitive-family, quantum-lift or performance-gate claim.',
        'native_imports': [], 'wall_seconds': round(time.monotonic() - started, 6),
        'cpu_seconds': round(resource.getrusage(resource.RUSAGE_SELF).ru_utime
                             + resource.getrusage(resource.RUSAGE_SELF).ru_stime, 6),
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, required=True)
    parser.add_argument('--packet', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--centre', type=int, required=True)
    parser.add_argument('--formal-receipt', type=Path)
    parser.add_argument('--expanded', type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error('Assertions must remain enabled')
    run(args.directory, args.packet, args.out, args.centre, args.formal_receipt, args.expanded)
