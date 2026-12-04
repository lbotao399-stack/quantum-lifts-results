#!/usr/bin/env python3
"""Registered four odd actions and four reverse actions on the actual omega.

Every intermediate native polynomial is saved losslessly.  Closure follows
from the separately certified uniform native odd anticommutators and trace
ideal preservation.  This program does not form a central projection or the
large parent differential.  Primitive independence remains a separate audit.
"""
from fractions import Fraction
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'algorithms/native_solver_20261204'))

import sp3_native as native
from sp3_verify import canonical_literal, q_literal
from stream_packet import WordInterner, read_rows
from super_transport import apply


def load(path):
    path = Path(path)
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == '.gz' else data)


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as source:
        for block in iter(lambda: source.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def resources(start_wall, start_cpu):
    self_usage = resource.getrusage(resource.RUSAGE_SELF)
    child = resource.getrusage(resource.RUSAGE_CHILDREN)
    return {'wall_ns': time.monotonic_ns() - start_wall,
            'self_cpu_ns': time.process_time_ns() - start_cpu,
            'completed_child_cpu_seconds': child.ru_utime + child.ru_stime,
            'ru_maxrss_kib_not_aggregate': self_usage.ru_maxrss}


def save_polynomial(path, row):
    """One canonical native [coefficient,word] record per gzip JSON line."""
    path = Path(path)
    temporary = path.with_name(path.name + '.partial')
    with temporary.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as compressed:
            for word, coefficient in sorted(row.items()):
                assert coefficient
                encoded = [str(coefficient), native.encoded(word)]
                compressed.write((json.dumps(encoded, separators=(',', ':')) + '\n').encode())
    temporary.replace(path)
    return {'path': path.name, 'bytes': path.stat().st_size,
            'sha256': sha256(path), 'native_trace_terms': len(row),
            'format': 'gzip JSON Lines; every line is [rational coefficient string, native encoded trace word]'}


def weight_check(row, expected):
    assert row
    for word in row:
        assert sum(map(len, word)) == 11
        found = [0] * 5
        for trace in word:
            for a, b, theta in trace:
                assert 0 <= a <= 3 and 0 <= b <= 3
                assert tuple(sorted(set(theta))) == theta
                assert set(theta) <= {0, 1, 2}
                found[0] += a; found[1] += b
                for flavour in theta:
                    found[2 + flavour] += 1
        assert found == expected, (found, expected)


def complete_q_preimage_support(detector):
    """All possible predecessors of the literal detector's word support.

    Q0 replaces one letter by two adjacent letters in one trace.  Signed
    cyclic rotations, reversals and trace permutations preserve cyclic
    adjacency.  Consequently every source word contributing to any detector
    coordinate is the canonicalization of one of the merges enumerated here.
    All coefficient signs are subsequently computed by independent q_literal.
    """
    sources = set()
    attempted = 0
    for word in detector:
        for trace_index, trace in enumerate(word):
            for position in range(len(trace)):
                if len(trace) < 2:
                    continue
                rotated = trace[position:] + trace[:position]
                left, right = rotated[:2]
                if set(left[2]).intersection(right[2]):
                    continue
                merged = (left[0] + right[0], left[1] + right[1],
                          tuple(sorted(left[2] + right[2])))
                changed = (merged,) + rotated[2:]
                raw = word[:trace_index] + (changed,) + word[trace_index + 1:]
                sign, canonical = canonical_literal(raw)
                attempted += 1
                if sign:
                    sources.add(canonical)
    return sorted(sources), attempted


def transpose_detector(detector):
    sources, attempted = complete_q_preimage_support(detector)
    result = {}
    literal_column_terms = 0
    for word in sources:
        image = q_literal({word: Fraction(1)})
        literal_column_terms += len(image)
        value = sum(detector.get(changed, 0) * coefficient
                    for changed, coefficient in image.items())
        if value:
            result[word] = value
    return result, {
        'full_native_detector_support': len(detector),
        'all_cyclic_adjacent_merges_attempted': attempted,
        'all_canonical_possible_predecessors': len(sources),
        'independent_literal_Q0_columns_evaluated': len(sources),
        'literal_column_terms_checked': literal_column_terms,
        'nonzero_transposed_detector_coordinates': len(result),
        'completeness_argument': 'Q0 splits one letter into two adjacent letters inside one trace. Dihedral canonicalization and trace permutation preserve their cyclic adjacency. Merging every cyclically adjacent pair in every detector word therefore includes every possible source contribution. Independent literal Q0 gives its full coefficient and all signs.'}


def construct(workdir, casimir_certificate, outdir):
    start_wall, start_cpu = time.monotonic_ns(), time.process_time_ns()
    workdir, outdir = Path(workdir).resolve(), Path(outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    assert not any(outdir.iterdir()), 'Use a new direct-transport output directory.'
    source_paths = [Path(__file__), HERE / 'super_transport.py', HERE / 'stream_packet.py',
                    ROOT / 'algorithms/native_solver_20261204/sp3_verify.py',
                    HERE / 'casimir_omega.py', HERE / 'PARENT_TRANSPORT_REGISTER.json',
                    HERE / 'PARENT_TRANSPORT_CONVENTION_CORRECTION.json',
                    HERE / 'native-odd-operator-controls.json']
    raw_pins = {str(path.relative_to(ROOT)): {'sha256': sha256(path), 'bytes': path.stat().st_size}
                for path in source_paths}
    for record in native.source_inputs():
        raw_pins.setdefault(record['path'], {'sha256': record['sha256'], 'bytes': record['bytes']})
    quotient_path = workdir / 'quotient.json.gz'
    input_paths = [quotient_path, workdir / 'receipt.json', Path(casimir_certificate).resolve()]
    input_pins = {str(path): {'sha256': sha256(path), 'bytes': path.stat().st_size}
                  for path in input_paths}
    registration = load(HERE / 'PARENT_TRANSPORT_REGISTER.json')
    correction = load(HERE / 'PARENT_TRANSPORT_CONVENTION_CORRECTION.json')
    operator_controls = load(HERE / 'native-odd-operator-controls.json')
    assert correction['definition_code_sha256'] == sha256(HERE / 'super_transport.py')
    assert operator_controls['passed'] and operator_controls['graded_commutator_checks'] == 1016
    assert operator_controls['code_sha256'] == sha256(HERE / 'super_transport.py')
    casimir = load(casimir_certificate)
    assert casimir['source_sha256'] == sha256(HERE / 'casimir_omega.py')
    assert casimir['operator_controls']['passed']
    assert casimir['class_pairing']['passed']
    assert casimir['class_pairing']['full_25_term_casimir_checked']
    assert casimir['class_pairing']['casimir_pairing'] == '-37'
    assert casimir['class_pairing']['quotient_sha256'] == sha256(quotient_path)
    order = [(record['flavour_index_zero_based'], {'plus': 0, 'minus': 1}[record['dotted_direction']])
             for record in registration['fixed_literal_operator_order']]
    assert order == [(1, 0), (1, 1), (2, 0), (2, 1)]
    native.save_json(outdir / 'input_pins.json', {
        'raw_source_pins': raw_pins, 'input_artifacts': input_pins,
        'prior_native_suspension_correction_used': True,
        'conditional_on_complete_omega_and_representation_certificates': True})
    source = read_rows(quotient_path, 'representatives.item', interner=WordInterner())
    assert len(source) == 1
    source = source[0]
    weight_check(source, [3, 3, 7, 0, 0])
    quotient = load(quotient_path)
    words = [native.decoded(word) for word in quotient['detector_coordinate_words']]
    assert len(quotient['detectors']) == 1
    detector = {words[int(i)]: Fraction(value) for i, value in quotient['detectors'][0]['coefficients']}
    assert len(detector) == 55
    del quotient
    stages, files = [], {}
    def record(name, **values):
        entry = {'stage': name, **values, **resources(start_wall, start_cpu)}
        stages.append(entry)
        native.save_json(outdir / 'progress.json', {'stages': stages})
        print(json.dumps(entry, sort_keys=True), flush=True)
    files['source_omega'] = save_polynomial(outdir / 'step_00_omega.jsonl.gz', source)
    record('actual_registered_omega', polynomial=files['source_omega'])
    row, expected = source, [3, 3, 7, 0, 0]
    for number, (flavour, dotted) in enumerate(order, 1):
        record('starting_registered_A', step=number, flavour_zero_based=flavour,
               dotted_zero_based=dotted, input_native_trace_terms=len(row))
        row = apply(row, flavour, dotted)
        expected = expected.copy(); expected[dotted] -= 1; expected[2 + flavour] += 1
        weight_check(row, expected)
        name = f'step_{number:02d}_' + ('parent' if number == 4 else 'forward') + '.jsonl.gz'
        files[f'forward_{number}'] = save_polynomial(outdir / name, row)
        record('completed_registered_A', step=number, flavour_zero_based=flavour,
               dotted_zero_based=dotted, weight=expected, polynomial=files[f'forward_{number}'])
    assert expected == [1, 1, 7, 2, 2]
    parent_terms = len(row)
    for number, (flavour, dotted) in enumerate(reversed(order), 5):
        record('starting_registered_reverse_B', step=number, flavour_zero_based=flavour,
               dotted_zero_based=dotted, input_native_trace_terms=len(row))
        row = apply(row, flavour, dotted, reverse=True)
        expected = expected.copy(); expected[dotted] += 1; expected[2 + flavour] -= 1
        weight_check(row, expected)
        name = f'step_{number:02d}_' + ('returned_omega' if number == 8 else 'reverse') + '.jsonl.gz'
        files[f'reverse_{number}'] = save_polynomial(outdir / name, row)
        record('completed_registered_reverse_B', step=number, flavour_zero_based=flavour,
               dotted_zero_based=dotted, weight=expected, polynomial=files[f'reverse_{number}'])
    assert expected == [3, 3, 7, 0, 0]
    transpose, transpose_proof = transpose_detector(detector)
    source_pairing = sum(transpose.get(word, 0) * coefficient for word, coefficient in source.items())
    return_pairing = sum(transpose.get(word, 0) * coefficient for word, coefficient in row.items())
    assert source_pairing == 1
    assert return_pairing != 0
    literal_return = row == {word: return_pairing * coefficient for word, coefficient in source.items()}
    files['transposed_native_detector'] = save_polynomial(outdir / 'transposed_detector.jsonl.gz', transpose)
    native.save_json(outdir / 'return_detector_proof.json', {
        'passed': True, **transpose_proof, 'source_pairing': str(source_pairing),
        'return_pairing': str(return_pairing),
        'literal_return_is_scalar_original_omega': literal_return,
        'transpose_polynomial': files['transposed_native_detector'],
        'no_full_parent_Q0_constructed': True})
    assert all(sha256(ROOT / name) == pin['sha256'] for name, pin in raw_pins.items())
    assert all(sha256(Path(name)) == pin['sha256'] for name, pin in input_pins.items())
    record('exact_nonzero_registered_parent_return', source_pairing=str(source_pairing),
           return_pairing=str(return_pairing), literal_return_is_scalar_original_omega=literal_return,
           parent_native_trace_terms=parent_terms, returned_native_trace_terms=len(row))
    result = {'passed': True, 'rank': 4, 'group': 'Sp(4)=USp(8)',
        'native_dotted_first_weight': [1, 1, 7, 2, 2], 'letter_length': 11,
        'registered_forward_order': order, 'registered_reverse_order': list(reversed(order)),
        'parent_native_trace_terms': parent_terms, 'returned_native_trace_terms': len(row),
        'source_detector_pairing': str(source_pairing), 'return_detector_pairing': str(return_pairing),
        'literal_return_is_scalar_original_omega': literal_return,
        'conditional_on_complete_omega_and_representation_certificates': True,
        'actual_omega_class_Casimir_from_pinned_certificate': '-37',
        'cohomology_highest_weight_scope': 'The parent cohomology class is highest weight in the selected covariant representation, subject to the separate representation argument. No literal highest-weight assertion is made about this unprojected cochain.',
        'closure_argument': 'All four registered suspended odd actions anticommute with the native Q0 on the complete checked letter domain. Derivation extends this identity to every product and trace. Every equivariant linear substitution preserves the complete finite trace ideal. Thus the certified finite closure of omega implies the finite closure of the saved parent without forming its large full Q0 residual.',
        'nonexactness_and_fortuity_argument': 'The four registered reverse chain maps preserve finite identities and formal cycles. Their nonzero exact pairing with the complete omega detector excludes a finite boundary and excludes any stable closed lift of the parent.',
        'complete_product_descendant_and_prior_family_quotient_decided_here': False,
        'quantum_or_physical_protection_claim': False,
        'central_Casimir_projection_or_square_recomputed': False,
        'full_parent_Q0_constructed': False,
        'full_polynomials': files, 'input_pins_sha256': sha256(outdir / 'input_pins.json'),
        'return_detector_proof_sha256': sha256(outdir / 'return_detector_proof.json'),
        'all_input_and_source_pins_unchanged': True,
        'resources': resources(start_wall, start_cpu),
        'no_performance_or_Pro_budget_claim': True}
    native.save_json(outdir / 'parent_transport_receipt.json', result)
    print(json.dumps(result, sort_keys=True), flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workdir', type=Path, required=True)
    parser.add_argument('--casimir-certificate', type=Path, required=True)
    parser.add_argument('--outdir', type=Path, required=True)
    args = parser.parse_args()
    construct(args.workdir, args.casimir_certificate, args.outdir)
