#!/usr/bin/env python3
"""Full rational quotient in exact following-basis coordinates.

This uses the whole native formal following basis as coordinates, with every
conversion checked as a literal rational trace-polynomial equality.  It is a
lossless change of matrix storage, not a smaller cochain or correction space.
"""
from collections import defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path
import subprocess
import sys

import ijson
import numpy as np
from flint import fmpz_mat, fmpq_mat, nmod_mat
from scipy.sparse import csr_matrix

from construct_omega import load, output, native, algebra, ROOT, RANK, PRIME, LENGTH
from integer_omega import IntegerWordRun
from integer_word_zero import normalized_frame
from modular_outgoing import matrix, rank_minor, relations as modular_relations
from outgoing_coordinates import assemble, coordinates
from stream_packet import WordInterner, read_rows


def item(path, prefix):
    with gzip.open(path, 'rb') as source:
        return next(ijson.items(source, prefix))


def decode_coefficients(rows):
    return [{int(i): Fraction(v) for i, v in row} for row in rows]


def export_coefficients(rows):
    return [[[i, str(v)] for i, v in sorted(row.items())] for row in rows]


def sparse_residues(rows, width, prime):
    entries, columns, starts = [], [], [0]
    for row in rows:
        for index, value in row.items():
            value = Fraction(value)
            entries.append(value.numerator * pow(value.denominator, -1, prime) % prime)
            columns.append(index)
        starts.append(len(entries))
    return csr_matrix((np.asarray(entries, dtype=np.int64), columns, starts),
                      shape=(len(rows), width))


def candidate_indices(selected_coordinates, identity_coordinates, kernel, free, width):
    selected = sparse_residues(selected_coordinates, width, PRIME)
    assert selected.shape[0] * (PRIME - 1)**2 < 2**63
    defects = np.asarray(selected.T @ kernel.T).T % PRIME
    identities = sparse_residues(identity_coordinates, width, PRIME).toarray()
    combined = np.vstack((identities, defects))
    pivots = native.pivots(matrix(combined.T, PRIME))
    fresh = [i - len(identities) for i in pivots if i >= len(identities)]
    return [free[i] for i in fresh], kernel[fresh]


def rational_candidates(run, centre, following, selected, selected_coordinates,
                        finite, free, residues, frame):
    if not free:
        return [], [], {'passed': True, 'candidate_count': 0, 'checks': []}
    accumulated, modulus = residues, PRIME
    reconstruction_primes, failures = [PRIME], []
    outgoing = None
    for prime in algebra.primes():
        if prime != PRIME:
            if outgoing is None:
                outgoing = [native.combine(following, row) for row in selected_coordinates]
            lib = native.library(run.work, 2 * RANK, prime)
            values = native.evaluate(outgoing, frame['degree'], frame['alphabet'],
                                     frame['samples'], RANK, prime, lib)
            new, _ = modular_relations(values, finite, prime, free)
            accumulated, modulus = algebra.crt_extend(accumulated, modulus, new, prime)
            reconstruction_primes.append(prime)
        try:
            reduced = algebra.reconstruct_rows(accumulated, modulus)
        except ValueError as error:
            failures.append({'modulus': modulus, 'reason': str(error)})
            continue
        coefficients = [{selected[i]: value for i, value in row.items()} for row in reduced]
        representatives = [native.combine(centre, row) for row in coefficients]
        defects = [native.q(row) for row in representatives]
        proof = run.certify_zero(defects, RANK, LENGTH + 1, frame['degree'],
                                frame, run.work, label='all generated finite closed representatives')
        if not proof['passed']:
            failures.append(proof)
            continue
        proof.update(reconstruction_primes=reconstruction_primes,
                     failed_reconstructions=failures, chosen_free_rows=free,
                     candidate_count=len(representatives))
        return coefficients, representatives, proof
    raise AssertionError('unreachable')


def trace_word_duals(basis, coordinate_duals):
    groups = defaultdict(list)
    for i, row in enumerate(basis):
        shapes = {native.shape(word) for word in row}
        assert len(shapes) == 1
        groups[shapes.pop()].append(i)
    answer = [dict() for _ in coordinate_duals]
    support = set().union(*(set(row) for row in coordinate_duals))
    for ids in groups.values():
        if not support.intersection(ids):
            continue
        words = sorted({word for i in ids for word in basis[i]})
        values = [[Fraction(basis[i].get(word, 0)) for word in words] for i in ids]
        residues = [[v.numerator * pow(v.denominator, -1, PRIME) % PRIME for v in row]
                    for row in values]
        columns = native.pivots(nmod_mat(residues, PRIME))
        assert len(columns) == len(ids)
        square = fmpq_mat([[str(values[i][j]) for j in columns] for i in range(len(ids))])
        rhs = fmpq_mat([[str(row.get(i, 0)) for row in coordinate_duals] for i in ids])
        solved = square.solve(rhs)
        for j, result in enumerate(answer):
            for i, column in enumerate(columns):
                value = Fraction(str(solved[i, j]))
                if value:
                    word = words[column]
                    assert word not in result
                    result[word] = value
        for j, result in enumerate(answer):
            for i in ids:
                assert sum(result.get(word, 0) * value for word, value in basis[i].items()) == coordinate_duals[j].get(i, 0)
    return answer


def exact_coordinate_detectors(identity_coordinates, defect_coordinates,
                               following, identity_images, defects):
    width = len(following)
    integral_identities, _ = native.clear_rows(identity_coordinates)
    integral_defects, denominators = native.clear_rows(defect_coordinates)
    identity_count = len(integral_identities)
    exact = fmpz_mat(identity_count, width,
                     (int(row.get(i, 0)) for row in integral_identities for i in range(width)))
    identity_rank = int(exact.rank())
    del exact
    identity_array = sparse_residues(integral_identities, width, PRIME).toarray()
    info = rank_minor(identity_array, PRIME)
    assert identity_rank == info['rank']
    if not defects:
        return [], [], {'identity_image_rank_over_Q': identity_rank,
                        'joint_identity_and_candidate_rank': identity_rank,
                        'dual_columns': [], 'all_exact_pairings_verified': True}
    selected_rows = [integral_identities[i] for i in info['rows']] + integral_defects
    residues = sparse_residues(selected_rows, width, PRIME).toarray()
    columns = native.pivots(matrix(residues, PRIME))
    assert len(columns) == identity_rank + len(defects)
    square = fmpq_mat([[int(row.get(i, 0)) for i in columns] for row in selected_rows])
    rhs = fmpq_mat(len(selected_rows), len(defects))
    for i, denominator in enumerate(denominators):
        rhs[identity_rank + i, i] = denominator
    solved = square.solve(rhs)
    coordinate_duals = [{columns[i]: Fraction(str(solved[i, j]))
                         for i in range(len(columns)) if solved[i, j]}
                        for j in range(len(defects))]
    literal_duals = trace_word_duals(following, coordinate_duals)
    words = sorted(set().union(*(set(row) for row in literal_duals)))
    lookup = {word: i for i, word in enumerate(words)}
    detectors = []
    for j, dual in enumerate(literal_duals):
        assert all(sum(dual.get(word, 0) * value for word, value in row.items()) == 0
                   for row in identity_images)
        pairings = [sum(dual.get(word, 0) * value for word, value in row.items()) for row in defects]
        assert pairings == [int(i == j) for i in range(len(defects))]
        detectors.append({'coefficients': [[lookup[word], str(value)] for word, value in sorted(dual.items())],
                          'pairings': [str(value) for value in pairings],
                          'all_identity_pairings_zero': True})
    return detectors, words, {
        'identity_image_rank_over_Q': identity_rank,
        'joint_identity_and_candidate_rank': identity_rank + len(defects),
        'dual_columns': list(range(len(words))),
        'all_exact_pairings_verified': True,
        'coordinate_basis': 'complete formal native following cochains',
        'coordinate_pivot_columns': columns,
        'every_coordinate_dual_converted_exactly_to_native_trace_words': True,
        'every_final_native_word_pairing_checked_over_Q': True}


def run_stage(formal_work, frame_work):
    formal_work, frame_work = Path(formal_work), Path(frame_work)
    action = formal_work / 'selected_outgoing.npy'
    if not action.exists():
        assemble(formal_work, frame_work, action)
    if not (formal_work / 'finite_outgoing_relations.json').exists():
        subprocess.run([sys.executable, '-B', str(Path(__file__).with_name('modular_outgoing.py')),
                        '--workdir', str(formal_work)], check=True)
    run = IntegerWordRun(formal_work)
    input_paths = [formal_work / name for name in [
        'formal_length11.json.gz', 'formal_length12.json.gz', 'stable_certificate.json',
        'formal_outgoing_coordinates.json.gz', 'finite_outgoing_relations.json']]
    input_paths += [frame_work / 'frame_length11.json.gz', frame_work / 'frame_length12.json.gz']
    input_paths += sorted(frame_work.glob('identities_block*.json.gz'))
    input_pins = {str(path.resolve()): native.sha256(path) for path in input_paths}
    code_names = ['quotient_stage.py', 'coordinate_quotient.py', 'modular_outgoing.py',
                  'integer_omega.py', 'integer_word_zero.py', 'integer_word_frame.cpp',
                  'outgoing_coordinates.py', 'stream_packet.py']
    code_paths = [Path(__file__).resolve().with_name(name) for name in code_names]
    output(formal_work / 'quotient_stage_inputs.json', {
        'fresh_task_input_sha256': input_pins,
        'source_pins': [{'path': str(path.relative_to(ROOT)), 'sha256': native.sha256(path),
                         'bytes': path.stat().st_size} for path in code_paths]})
    interner = WordInterner()
    centre = read_rows(formal_work / 'formal_length11.json.gz', 'basis.item', interner=interner)
    following = read_rows(formal_work / 'formal_length12.json.gz', 'basis.item', interner=interner)
    assert len(centre) == 11627 and len(following) == 5699
    stable = load(formal_work / 'stable_certificate.json')
    selected = stable['outgoing']['rows']
    coordinate_record = load(formal_work / 'formal_outgoing_coordinates.json.gz')
    assert coordinate_record['selected_formal_source_ids'] == selected
    selected_coordinates = decode_coefficients(coordinate_record['coordinates'])
    frames = {i: normalized_frame(load(frame_work / f'frame_length{i}.json.gz')) for i in (11, 12)}
    source_relations, identity_polynomials, identity_blocks = [], [], []
    for index, block in enumerate(frames[11]['samples']['blocks']):
        path = frame_work / f'identities_block{index}.json.gz'
        local = decode_coefficients(item(path, 'coefficients'))
        ids = block['source_indices']
        global_coefficients = [{ids[i]: value for i, value in row.items()} for row in local]
        polynomials = read_rows(path, 'polynomials.item', interner=interner)
        assert polynomials == [native.combine(centre, row) for row in global_coefficients]
        first = len(source_relations)
        source_relations.extend(global_coefficients); identity_polynomials.extend(polynomials)
        identity_blocks.append({'source_indices': ids,
            'relation_indices': list(range(first, len(source_relations))),
            'frame': {k: v for k, v in block.items() if k not in ('skeleton', 'source_indices', 'coordinate_offset')},
            'proof': item(path, 'proof')})
    assert len(source_relations) == len(centre) - frames[11]['dimension'] == 188
    output(formal_work / 'identity_proof.json', {'passed': True,
        'relation_dimension': len(source_relations), 'formal_dimension': len(centre),
        'blocks': identity_blocks,
        'proof_scope': 'Every source jet-type summand, with complete native frame and bounded-CRT proof.'})
    identity_images = [native.q(row) for row in identity_polynomials]
    identity_coordinates, identity_coordinate_proof = coordinates(identity_images, following)
    output(formal_work / 'identity_outgoing_coordinates.json.gz', {
        'coordinates': export_coefficients(identity_coordinates), 'proof': identity_coordinate_proof})
    elimination = load(formal_work / 'finite_outgoing_relations.json')
    assert elimination['relations_sha256'] == native.sha256(formal_work / 'finite_outgoing_relations.npy')
    assert elimination['fresh_input_sha256']['selected_outgoing.npy'] == native.sha256(action)
    kernel = np.load(formal_work / 'finite_outgoing_relations.npy')
    finite = elimination['minor']
    free, residues = candidate_indices(selected_coordinates, identity_coordinates,
        kernel, elimination['free_rows'], len(following))
    output(formal_work / 'candidate_selection.json', {'finite_minor': finite,
        'unfrozen_candidate_rows': free, 'complete_selected_columns': selected,
        'full_following_basis_used_as_exact_coordinates': True,
        'identity_coordinate_certificate_sha256': native.sha256(formal_work / 'identity_outgoing_coordinates.json.gz')})
    run.log('complete_modular_quotient_candidate_selection', outgoing_rank_lower_bound=finite['rank'],
            candidate_count=len(free), exact_following_coordinate_dimension=len(following))
    coefficients, representatives, representative_proof = rational_candidates(run, centre, following,
        selected, selected_coordinates, finite, free, residues, frames[12])
    output(formal_work / 'generated_representatives.json.gz', {
        'representative_coefficients': export_coefficients(coefficients),
        'representatives': native.export_rows(representatives), 'proof': representative_proof})
    run.log('complete_rational_representatives', count=len(representatives))
    defects = [native.q(row) for row in representatives]
    defect_coordinates, defect_coordinate_proof = coordinates(defects, following)
    detectors, words, detector_proof = exact_coordinate_detectors(identity_coordinates,
        defect_coordinates, following, identity_images, defects)
    detector_proof['defect_coordinate_proof'] = defect_coordinate_proof
    incoming_rank = stable['incoming']['rank'] - (len(source_relations) - detector_proof['identity_image_rank_over_Q'])
    upper = frames[11]['dimension'] - incoming_rank - finite['rank']
    assert upper == len(representatives)
    finite_certificate = {'cohomology_dimension': upper, 'fortuitous_quotient_dimension': upper,
        'incoming_rank': incoming_rank, 'outgoing_rank': finite['rank'], 'outgoing_minor': finite,
        'finite_relation_dimension': len(source_relations),
        'finite_identity_image_rank': detector_proof['identity_image_rank_over_Q'],
        'universal_closed_image_dimension': 0, 'exact_finite_upper_bound': upper,
        'exact_dual_lower_bound': len(representatives),
        'full_incoming_coverage': 'The complete formal predecessor image is the complete formal kernel, by the saved exact nilpotence and matching rank bounds. Defining traces generate every finite predecessor. The full intersection with every finite source identity is retained.',
        'primitive_quotient_decided': False, 'novelty_decided': False, 'F_C04_complete': False}
    output(formal_work / 'quotient.json.gz', {
        'source_relation_coefficients': export_coefficients(source_relations),
        'representative_coefficients': export_coefficients(coefficients),
        'representatives': native.export_rows(representatives),
        'detector_coordinate_words': [native.encoded(word) for word in words], 'detectors': detectors})
    output(formal_work / 'representative_proof.json', representative_proof)
    output(formal_work / 'detector_proof.json', detector_proof)
    output(formal_work / 'finite_certificate.json', finite_certificate)
    assert all(native.sha256(Path(path)) == value for path, value in input_pins.items())
    run.log('complete_exact_classical_fortuity_quotient', quotient_dimension=upper,
            finite_incoming_rank=incoming_rank, finite_outgoing_rank=finite['rank'],
            independent_final_verification_and_primitive_audit_pending=True)
    output(formal_work / 'quotient_stage_complete.json', {'passed': True,
        'finite_certificate': finite_certificate, 'fresh_input_hashes_unchanged': True,
        'independent_final_verification_pending': True, 'primitive_quotient_decided': False,
        'code_sha256': native.sha256(Path(__file__))})
