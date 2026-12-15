"""Known Sp3 controls for generic quantum code; never a new-rank trial."""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import os
import resource
import sys
import time

from native_space import native
from quantum_lift import CompleteProvider, decide
from quantum_native import bare_order_bound, charges
from quantum_verify import direct_strip_check
from quantum_candidate import decide_candidate
from quantum_block_verify import CompleteBlockChecker
from exact_linear import add_scaled
from runtime_frame import information as runtime_information

ROOT = Path(__file__).resolve().parents[2]
SCOPE = {'purpose': 'Generic preparation on two slices of one known protected Sp3 strip; zero discovery credit',
         'rank': 3, 'blocks': [{'weight': [1, 1, 2, 1, 1], 'length': 4},
                              {'weight': [0, 0, 3, 2, 2], 'length': 5}],
         'native_kernel_controls': 'Fixed trace templates and their first jet dressings, only Sp3',
         'complete_matrix_check': 'All Q0/Q1/Q2 columns of the full relevant finite strip',
         'new_rank_or_target_computation': False,
         'allowed_physical_claim': False}


def template_bank():
    phi = [(0, 0, (i,)) for i in range(3)]
    psi = [(0, 0, pair) for pair in ((0, 1), (0, 2), (1, 2))]
    f = (0, 0, (0, 1, 2))
    templates = [((phi[0], psi[2]),), ((phi[1], psi[1]),),
                 ((phi[2], psi[0]),), ((psi[0], psi[1], psi[2]),),
                 ((f, psi[0], phi[2], phi[0]),),
                 ((f, psi[1], phi[1], phi[1]),),
                 ((f, psi[2], phi[0], phi[1]),),
                 ((f, psi[0]), (phi[2], phi[0])),
                 ((phi[0], phi[1]), (psi[1], psi[2]))]
    candidates = list(templates)
    for word in templates:
        for trace_index, trace in enumerate(word):
            for letter_index, (a, b, theta) in enumerate(trace):
                for da, db in ((1, 0), (0, 1)):
                    changed = [list(value) for value in word]
                    changed[trace_index][letter_index] = (a + da, b + db, theta)
                    candidates.append(tuple(tuple(value) for value in changed))
    result = set()
    for word in candidates:
        sign, value = native.canonical(word)
        if sign:
            assert bare_order_bound(*charges(value)) <= 2
            result.add(value)
    return sorted(result)


def kernel_checks(quantum):
    rows, positive = [], Counter()
    for word in template_bank():
        polynomial = {word: Fraction(1)}
        terms = {}
        for order in range(3):
            image = quantum.action(polynomial, order)
            terms[str(order)] = len(image)
            positive[str(order)] += bool(image)
        for order in range(5):
            assert not quantum.identity(polynomial, order), ('Native quantum nilpotence', word, order)
        rows.append({'word': native.encoded(word), 'weight_and_length': charges(word),
                     'image_term_counts': terms, 'all_Q_squared_orders_0_through_4': True})
    assert positive['1'] and positive['2'], 'Controls must exercise nonzero positive kernels'
    return {'passed': True, 'rank': 3, 'words': len(rows),
            'nonzero_action_counts': dict(positive), 'rows': rows}


def source_snapshot(destination, quantum):
    paths = {Path(__file__).resolve()}
    # These definitions are imported lazily only after the calculation starts.
    # Their bytes must nevertheless be preserved before the first native call.
    paths.update(Path(__file__).with_name(name) for name in
                 ('identity_cohomology.py', 'runtime_frame.py', 'runtime_frame.cpp'))
    for module in tuple(sys.modules.values()):
        value = getattr(module, '__file__', None)
        if value:
            path = Path(value).resolve()
            if path.is_relative_to(ROOT) and path.suffix == '.py':
                paths.add(path)
    for item in native.source_inputs():
        paths.add(ROOT / item['path'])
    paths.update(Path(item['actual_path']) for item in quantum.loaded_inputs)
    records = []
    for path in sorted(paths):
        relative = path.relative_to(ROOT) if path.is_relative_to(ROOT) else Path('quantum-public-code') / path.name
        target = destination / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        data = path.read_bytes()
        target.write_bytes(data)
        records.append({'actual_path': str(path), 'snapshot': str(relative),
                        'sha256': sha256(data).hexdigest(), 'bytes': len(data)})
    return records


def run(workdir):
    workdir = Path(workdir).resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    assert not any(workdir.iterdir()), 'Controls require a fresh work directory'
    native.save_json(workdir / 'CONTROL_SCOPE.json', SCOPE)
    start = time.monotonic_ns()

    def checkpoint(message, **values):
        print(json.dumps({'stage': message, **values}, sort_keys=True), flush=True)

    provider = CompleteProvider(3, workdir / 'computation', checkpoint,
                                kernel_source=os.environ.get('SP_GENERAL_QUANTUM_SOURCE'))
    snapshot = source_snapshot(workdir / 'source-snapshot', provider.quantum)
    native.save_json(workdir / 'SOURCE_START.json', snapshot)
    controls = kernel_checks(provider.quantum)
    native.save_json(workdir / 'KERNEL_CONTROLS.json', controls)
    checkpoint('native Q0/Q1/Q2 controls passed', words=controls['words'])
    results, checks = [], []
    for index, block in enumerate(SCOPE['blocks']):
        prefix = 'quantum-control-' + str(index)
        result = decide(provider, tuple(block['weight']), block['length'], prefix)
        checkpoint('complete recursive quantum decision', block=index,
                   dimension=result['all_order_leading_dimension'])
        direct = direct_strip_check(provider, tuple(block['weight']), block['length'], result, prefix)
        checkpoint('full quantum matrices independently agree', block=index,
                   dimension=direct['all_order_leading_dimension'])
        results.append(result)
        checks.append(direct)
    assert len(results[1]['all_outgoing_corrections']['stages']) == 2
    assert results[1]['all_outgoing_corrections']['stages'][0]['new_complete_homogeneous_cohomology_dimension'] > 0
    centre = provider.node(tuple(SCOPE['blocks'][0]['weight']), SCOPE['blocks'][0]['length'])
    candidate = dict(centre.cohomology['representatives'][0])
    boundary = next(vector for vector in centre.incoming if vector)
    add_scaled(candidate, boundary, 1)
    candidate_result = decide_candidate(provider, centre.space.weight, centre.space.length,
        native.combine(centre.space.finite_rows, candidate), results[0], 'literal-candidate-control')
    assert candidate_result['status'] == 'all_order_survivor'
    assert candidate_result['classical_exact_part_primitive']
    checker = CompleteBlockChecker(provider)
    classical_check = checker.verify_classical_inputs()
    block_checks = [checker.block(result) for result in results]
    candidate_check = checker.candidate(candidate_result, results[0])
    native.save_json(workdir / 'BLOCK_CERTIFICATE_CHECK.json', {
        'passed': True, 'classical': classical_check, 'blocks': block_checks,
        'literal_candidate': candidate_check, 'complete_family_stages': checker.family_stages,
        'residual_columns_reconstructed': checker.residual_columns,
        'candidate_is_only_a_known_protected_control': True})
    checkpoint('complete block certificates and literal candidate agree with direct matrices')
    assert all(sha256(Path(item['actual_path']).read_bytes()).hexdigest() == item['sha256']
               for item in snapshot), 'Executed source changed during control'
    usage, children = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    receipt = {'passed': True, 'scope': SCOPE, 'wall_ns': time.monotonic_ns() - start,
               'cpu_seconds': usage.ru_utime + usage.ru_stime + children.ru_utime + children.ru_stime,
               'peak_self_rss_bytes': usage.ru_maxrss * 1024,
               'source_snapshot_unchanged': True, 'sources': snapshot,
               'generic_runtime_dependency': runtime_information(),
               'kernel_words': controls['words'],
               'blocks': [{'weight': result['weight'], 'length': result['length'],
                           'classical_cohomology_dimension': result['classical_cohomology_dimension'],
                           'all_order_leading_dimension': result['all_order_leading_dimension'],
                           'outgoing_orders': len(result['all_outgoing_corrections']['stages']),
                           'all_homogeneous_dimensions': [stage['new_complete_homogeneous_cohomology_dimension']
                               for stage in result['all_outgoing_corrections']['stages']]}
                          for result in results],
               'complete_direct_matrix_check': True,
               'complete_block_certificate_check': True,
               'literal_candidate_with_nonzero_exact_part_checked': True,
               'direct_incoming_columns': [direct['all_incoming_columns'] for direct in checks],
               'direct_outgoing_columns': [direct['all_outgoing_columns'] for direct in checks],
               'all_generated_spaces': len(provider.spaces),
               'new_rank_or_target_computation': False}
    native.save_json(workdir / 'RECEIPT.json', receipt)
    print(json.dumps(receipt, sort_keys=True), flush=True)
    return receipt


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--work', required=True)
    args = parser.parse_args()
    run(args.work)
