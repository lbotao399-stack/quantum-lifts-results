#!/usr/bin/env python3
"""Candidate-free complete SO(11) third-page certificate.

Only pinned mathematical code is read from --sources. Native coefficients,
dual rows, relation bases, quotient ranks and corrections are constructed in
the run. The optimized source is the prospectively declared tensor-natural
Pfaffian primitive; the reference source uses the original primitive.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import argparse
import json
import os
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
COLOURS = 11
POWER = 6


def compact(data):
    return json.dumps(data, sort_keys=True, separators=(',', ':')).encode() + b'\n'


def write(path, data):
    path.write_bytes(compact(data))


def setup(sources):
    sources = sources.resolve()
    runtime = sources.parent / 'su3_independent_prime_20261118/runtime/work/sp3-native.nosync'
    if not (sources / 'orthogonal_glueball_second_pair.py').is_file() or not runtime.is_dir():
        raise ValueError('Supply the pinned public source tree and its sibling native runtime')
    os.environ['N4_TRACE_RUNTIME'] = str(runtime)
    sys.path[:0] = [str(HERE), str(sources)]
    forbidden = {'.json', '.gz', '.pkl', '.pickle', '.npy', '.npz'}

    def forbid_answers(event, args):
        if event != 'open' or not isinstance(args[0], (str, bytes, os.PathLike)):
            return
        path = Path(os.fsdecode(args[0])).resolve()
        if path.is_relative_to(sources.parent) and path.suffix in forbidden:
            raise RuntimeError('Task-specific archived input prohibited: ' + str(path))

    sys.addaudithook(forbid_answers)
    return sources


def fraction(value):
    return Fraction(str(value))


def matrix_json(matrix):
    return [[str(matrix[i, j]) for j in range(matrix.ncols())] for i in range(matrix.nrows())]


def ordered_targets(basis, selected):
    import mixed_incoming as traces
    from orthogonal_glueball_first_pair import PHI, GHOSTS, orientations
    from rank_four_lowered_replay import terminal
    ordered = {}
    for i in selected:
        monomial = basis[i]
        choices = [orientations(tuple(letter for letter, n in zip(GHOSTS + PHI, weight)
                                      for _ in range(n))) for weight in monomial]
        for raw in product(*choices):
            sign, word = traces.so_canon(raw)
            if sign and word not in ordered:
                orientation, check = terminal(word)
                assert orientation and check == monomial
                ordered[word] = i, orientation
    return ordered


def full_adjoint_check(dual):
    """Enumerate the union of every possible nonzero Q0/Q1 input column."""
    import mixed_incoming as traces
    from orthogonal_glueball_adjoint_replay import parents
    from orthogonal_glueball_second_pair import S, first_score, predecessors, tree_columns
    from orthogonal_glueball_third_pair import decode
    from rank_four_lowered_replay import Q1d_multi, terminal
    pure = (S,) * POWER
    orientation, monomial = terminal(pure)
    first = {w: Fraction(first_score(COLOURS, w)) for w in predecessors([pure])
             if first_score(COLOURS, w)}
    second = {decode(w): Fraction(v) for w, v in dual['scores']}
    records = []
    for order, covector, lower in ((1, first, {pure: 1}), (2, second, first)):
        columns = sorted(tree_columns(covector) | set(parents(lower, active_even=False)))
        digest = sha256()
        for word in columns:
            quantum = Fraction()
            for raw, c in Q1d_multi(word, COLOURS, 'SO_odd').items():
                if order == 1:
                    sign, target = terminal(raw)
                    if target == monomial:
                        quantum += orientation * sign * c
                else:
                    sign, target = traces.so_canon(raw)
                    quantum -= sign * c * first.get(target, 0)
            classical = sum(c * covector.get(w, 0) for w, c in traces.q({word: 1}).items())
            assert classical == quantum
            digest.update(compact([word, str(classical), str(quantum)]))
        records.append({'order': order, 'complete_column_count': len(columns),
                        'all_column_identity_sha256': digest.hexdigest()})
    return records


def generate_relations(dual, workers, optimized=False):
    from concurrent.futures import ProcessPoolExecutor
    from multiprocessing import get_context
    from orthogonal_glueball_second_sources import Relation, specs, evaluate, ranks
    specifications = []
    for spec in specs(POWER):
        relation = Relation(POWER, spec)
        if relation.pf_degree > COLOURS:
            specifications.append(spec)
        relation.clear()
    tasks = [(s, dual['scores'], COLOURS, POWER) for s in specifications]
    if optimized:
        from so11_pfaffian import evaluate_correction
        evaluator = evaluate_correction
    else:
        evaluator = evaluate
    with ProcessPoolExecutor(workers, mp_context=get_context('fork')) as pool:
        rows = list(pool.map(evaluator, tasks))
    return {'dual': dual, 'rows': rows, **ranks(rows)}


def _optimized_interval(bounds):
    """Accumulate the entire inverse Q1 parent set in covariant orbits."""
    import mixed_incoming as traces
    from rank_four_lowered_replay import Q1d_multi, terminal
    from so11_algebra import coefficient_orbit
    start, end = bounds
    rows = defaultdict(Counter)
    forced_zero = 0
    for parent in CONTRACTION_PARENTS[start:end]:
        values = Counter()
        for raw, c in Q1d_multi(parent, COLOURS, 'SO_odd').items():
            sign, target = terminal(raw)
            if sign and target in FIRST_POSITIONS:
                values[FIRST_POSITIONS[target]] += sign * c
            sign, target = traces.so_canon(raw)
            if sign:
                values[THIRD_POSITION] -= sign * c * CORRECTED_DUAL.get(target, 0)
        values = {k: c for k, c in values.items() if c}
        if not values:
            continue
        representative, orientation = coefficient_orbit(parent)
        if not orientation:
            forced_zero += 1
            continue
        for k, c in values.items():
            rows[representative][k] += orientation * c
    return start, end, forced_zero, {w: dict(c) for w, c in rows.items()}


def _group_interval(bounds):
    from so11_algebra import coefficient_orbit_data
    start, end = bounds
    rows = defaultdict(list)
    forced_zero = 0
    for parent in CONTRACTION_PARENTS[start:end]:
        representative, sign, permutation, swap = coefficient_orbit_data(parent)
        if not sign:
            forced_zero += 1
        else:
            inverse = tuple(permutation.index(i) for i in range(3))
            rows[representative].append((inverse, swap))
    return start, end, forced_zero, dict(rows)


def _orbit_action_interval(bounds):
    """Compute Q1 once per orbit, then restore every original contribution.

    Q1 has permutation character det(flavour)*det(dotted). Multiplying by
    the source's determinant cubes leaves character one. Thus after pulling
    an output back by the recorded inverse permutation, only its native
    coordinate sign remains. This is the full contraction, not a sample.
    """
    import mixed_incoming as traces
    from rank_four_lowered_replay import Q1d_multi, terminal
    from so11_algebra import permute_word
    start, end = bounds
    rows = {}
    for parent in ACTION_ORBITS[start:end]:
        action = Counter()
        for raw, c in Q1d_multi(parent, COLOURS, 'SO_odd').items():
            sign, word = traces.so_canon(raw)
            if sign:
                action[word] += sign * c
        values = Counter()
        for permutation, swap in PARENT_TRANSFORMS[parent]:
            for word, c in action.items():
                if not c:
                    continue
                sign, target = permute_word(word, permutation, swap)
                if not sign:
                    continue
                orientation, monomial = terminal(target)
                if orientation and monomial in FIRST_POSITIONS:
                    values[FIRST_POSITIONS[monomial]] += sign * orientation * c
                values[THIRD_POSITION] -= sign * c * CORRECTED_DUAL.get(target, 0)
        values = {i: c for i, c in values.items() if c}
        if values:
            rows[parent] = values
    return start, end, rows


def _coefficient_interval(bounds):
    from so11_pfaffian import source_relation
    from orthogonal_glueball_third_pair import encode
    from so11_algebra import natural_leading_terms
    global COEFFICIENT_RELATION
    if 'COEFFICIENT_RELATION' not in globals():
        COEFFICIENT_RELATION = source_relation()
    relation = COEFFICIENT_RELATION
    start, end = bounds
    result = Counter()
    digest = sha256()
    nonzero = 0
    coefficients = []
    for parent in CONTRACTION_ORBITS[start:end]:
        expansion = natural_leading_terms(parent)
        source = sum(c * relation.coefficient(encode(w)) for w, c in expansion.items())
        coefficients.append([parent, str(source)])
        digest.update(compact([parent, str(source)]))
        if source:
            nonzero += 1
            for i, c in CONTRACTION_WEIGHTS[parent].items():
                result[i] += c * source
    return start, end, nonzero, {i: str(c) for i, c in result.items() if c}, digest.hexdigest(), coefficients


def optimized_contractions(case, workers, orbit_action=True):
    from concurrent.futures import ProcessPoolExecutor
    from multiprocessing import get_context
    from flint import fmpq_mat
    from orthogonal_glueball_adjoint_replay import parents
    from orthogonal_glueball_relation_span import quotient_functional
    from orthogonal_glueball_third_pair import decode
    from so11_algebra import invariant_frame
    global CONTRACTION_PARENTS, FIRST_POSITIONS, THIRD_POSITION, CORRECTED_DUAL
    global CONTRACTION_ORBITS, CONTRACTION_WEIGHTS
    global ACTION_ORBITS, PARENT_TRANSFORMS
    basis, selected, kernel, raising_blocks = invariant_frame((4, 4, 2, 2, 2))
    ordered = ordered_targets(basis, selected)
    functional, definition = quotient_functional(case)
    CORRECTED_DUAL = {decode(w): c for w, c in functional.items()}
    FIRST_POSITIONS = {basis[j]: k for k, j in enumerate(selected)}
    THIRD_POSITION = len(selected)
    CONTRACTION_PARENTS = sorted(set(parents(set(ordered) | set(CORRECTED_DUAL))))
    bounds = [(i, min(i + 80, len(CONTRACTION_PARENTS)))
              for i in range(0, len(CONTRACTION_PARENTS), 80)]
    CONTRACTION_WEIGHTS = defaultdict(Counter)
    forced_zero = 0
    if orbit_action:
        PARENT_TRANSFORMS = defaultdict(list)
        with ProcessPoolExecutor(workers, mp_context=get_context('fork')) as pool:
            for start, end, zeros, rows in pool.map(_group_interval, bounds):
                forced_zero += zeros
                for word, transforms in rows.items():
                    PARENT_TRANSFORMS[word].extend(transforms)
        assert sum(map(len, PARENT_TRANSFORMS.values())) + forced_zero == len(CONTRACTION_PARENTS)
        ACTION_ORBITS = sorted(PARENT_TRANSFORMS)
        action_bounds = [(i, min(i + 40, len(ACTION_ORBITS))) for i in range(0, len(ACTION_ORBITS), 40)]
        with ProcessPoolExecutor(workers, mp_context=get_context('fork')) as pool:
            for start, end, rows in pool.map(_orbit_action_interval, action_bounds):
                CONTRACTION_WEIGHTS.update(rows)
    else:
        with ProcessPoolExecutor(workers, mp_context=get_context('fork')) as pool:
            for start, end, zeros, rows in pool.map(_optimized_interval, bounds):
                forced_zero += zeros
                for word, values in rows.items():
                    for i, c in values.items():
                        CONTRACTION_WEIGHTS[word][i] += c
    CONTRACTION_WEIGHTS = {w: {i: c for i, c in row.items() if c}
                           for w, row in CONTRACTION_WEIGHTS.items() if any(row.values())}
    CONTRACTION_ORBITS = sorted(CONTRACTION_WEIGHTS)
    print(json.dumps({'stage': 'contractions', 'complete_parents': len(CONTRACTION_PARENTS),
                      'nonzero_orbit_rows': len(CONTRACTION_ORBITS),
                      'first_frame_coordinates': len(selected)}), flush=True)
    bounds = [(i, min(i + 40, len(CONTRACTION_ORBITS)))
              for i in range(0, len(CONTRACTION_ORBITS), 40)]
    totals = Counter()
    blocks = []
    source_coefficients = []
    with ProcessPoolExecutor(workers, mp_context=get_context('fork')) as pool:
        for start, end, nonzero, row, digest, coefficients in pool.map(_coefficient_interval, bounds):
            for i, c in row.items():
                totals[i] += Fraction(c)
            blocks.append([start, end, nonzero, digest])
            source_coefficients.extend(coefficients)
            if len(blocks) % 20 == 0:
                print(json.dumps({'stage': 'source_coefficients', 'orbits_done': end,
                                  'orbits_total': len(CONTRACTION_ORBITS)}), flush=True)
    restricted = fmpq_mat([[str(totals[i])] for i in range(len(selected))])
    full = kernel * restricted
    for block in raising_blocks:
        assert fmpq_mat(block['matrix']) * full == fmpq_mat(len(block['matrix']), 1)
    reconstruction = {'weight': [4, 4, 2, 2, 2], 'basis': basis, 'coordinate_frame': selected,
                      'kernel': matrix_json(kernel), 'raising_blocks': raising_blocks,
                      'restricted_action': [str(totals[i]) for i in range(len(selected))]}
    assert [row[0] for row in source_coefficients] == CONTRACTION_ORBITS
    contraction_rows = [
        {'parent': parent, 'source_coefficient': coefficient,
         'weights': [[i, str(c)] for i, c in sorted(CONTRACTION_WEIGHTS[parent].items())]}
        for parent, coefficient in source_coefficients]
    return {'first_trace': [str(full[i, 0]) for i in range(len(basis))],
            'third_coordinate': str(totals[THIRD_POSITION]), 'reconstruction': reconstruction,
            'complete_parents': len(CONTRACTION_PARENTS), 'source_orbits': len(CONTRACTION_ORBITS),
            'quantum_action_orbits': len(ACTION_ORBITS) if orbit_action else None,
            'negative_stabilizer_parents': forced_zero, 'coefficient_blocks': blocks,
            'contraction_rows': contraction_rows,
            'query_count': len(selected) + 1,
            'source_coefficients_sha256': sha256(compact(source_coefficients)).hexdigest(),
            'corrected_dual_definition': definition,
            'all_orbit_weights_sha256': sha256(compact([[w, [[i, str(c)] for i, c in sorted(v.items())]]
                                                       for w, v in sorted(CONTRACTION_WEIGHTS.items())])).hexdigest()}


def baseline_contractions(case, workers):
    from orthogonal_glueball_adjoint_replay import first_action, run
    first = first_action(case, workers)
    third = run(case, workers)
    return {'first_trace': first['first_trace'], 'third_coordinate': third['coordinate'],
            'original_first_action': first, 'original_third_pairing': third}


def correction_solve(case, first_trace):
    from flint import fmpq_mat
    from orthogonal_glueball_cartan_basis import matrix
    rows = fmpq_mat([r['cartan'] for r in case['rows']])
    trace = fmpq_mat([first_trace])
    plane = trace * matrix(POWER)
    reduced, rank = rows.transpose().rref()
    selected = [next(j for j in range(reduced.ncols()) if reduced[i, j]) for i in range(rank)]
    red_columns, _ = rows.rref()
    columns = [next(j for j in range(red_columns.ncols()) if red_columns[i, j]) for i in range(rank)]
    minor = fmpq_mat([[rows[i, j] for j in columns] for i in selected])
    values = fmpq_mat([[plane[0, j] for j in columns]])
    weights = values * minor.inv()
    selected_rows = fmpq_mat([[rows[i, j] for j in range(rows.ncols())] for i in selected])
    assert weights * selected_rows == plane
    coefficients = {str(j): str(weights[0, i]) for i, j in enumerate(selected) if weights[0, i]}
    return {'all_first_Cartan_coordinates': [str(x) for x in plane.tolist()[0]],
            'selected_relation_rows': selected, 'minor_columns': columns,
            'independence_minor': str(minor.det()), 'correction_coefficients': coefficients,
            'full_commuting_residual_verified': True,
            'homogeneous_correction_rule': 'All ker(Q0) corrections remain allowed; complete lower-page adjoints annihilate their target images.'}


def run(sources, work, mode='optimized', workers=1, verify=True):
    work = work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    files = ['so11.py', 'so11_algebra.py', 'so11_pfaffian.py', 'so11_oracle.py']
    verifier = HERE / 'so11_independent_certificate_native.py'
    if verify:
        if not verifier.is_file():
            raise RuntimeError('The independent complete certificate checker must be installed before an accepted run')
        files += ['so11_independent_certificate_native.py',
                  'so11_independent_certificate.py', 'so11_independent_algebra.py',
                  'so11_pfaffian_native.py', 'so11_pfaffian_native.cpp']
    snapshot = {name: sha256((HERE / name).read_bytes()).hexdigest() for name in files}
    write(work / 'CODE_SNAPSHOT.json', snapshot)
    setup(sources)
    if not __debug__ or workers < 1 or mode not in ('baseline', 'optimized'):
        raise ValueError('Assertions, a positive worker count and a registered mode are required')
    from orthogonal_glueball_second_pair import second_dual
    from orthogonal_glueball_relation_span import run as complete_relations
    from orthogonal_glueballs.so11_j36.terminal_primitive import check_terminal
    stages = []

    def stage(name, function):
        print(json.dumps({'stage': name, 'status': 'started'}), flush=True)
        start = time.monotonic()
        result = function()
        stages.append({'stage': name, 'seconds': time.monotonic() - start, 'exit_code': 0})
        print(json.dumps(stages[-1]), flush=True)
        return result

    dual = stage('construct_both_adjoint_rows', lambda: second_dual(COLOURS, POWER))
    adjoint_checks = stage('complete_adjoint_column_checks', lambda: full_adjoint_check(dual))
    case = stage('construct_all_correction_relations', lambda: generate_relations(dual, workers, mode == 'optimized'))
    write(work / 'generated-correction-relations.json', case)
    def lower_relations():
        import orthogonal_glueball_relation_span as span
        original = span.Relation
        if mode == 'optimized':
            from so11_pfaffian import CyclicRelation
            span.Relation = CyclicRelation
        try:
            return complete_relations(case, work / 'generated-lower-relations.json', workers, 640, 100)
        finally:
            span.Relation = original
    lower = stage('complete_lower_page_relation_space', lower_relations)
    assert lower['rank'] == lower['grade_two_flavour_singlet_relations']
    assert not lower['nonzero_residuals']
    contractions = stage('complete_source_action', lambda: (optimized_contractions if mode == 'optimized'
                                                           else baseline_contractions)(case, workers))
    correction = stage('solve_full_first_correction', lambda: correction_solve(case, contractions['first_trace']))
    assert Fraction(contractions['third_coordinate']) != 0
    terminal = stage('complete_terminal_primitive', lambda: check_terminal(export=True))
    source_definition = {'type': 'tensor_natural_Pfaffian_primitive' if mode == 'optimized'
                         else 'original_first_odd_trace_Pfaffian_primitive',
                         'degree': 15, 'scalar_determinant_degree': 3,
                         'odd_markers': [0, 1, 2, 3, 4, 5], 'double_ghost_tiles': 0,
                         'trace_log_normalization': '1/2 Tr log(1+A)',
                         'reversal_primitive_normalization': '1/2',
                         'native_Qr_normalization_changed': False,
                         'complete_native_coefficient_oracle': 'so11_oracle.NativeChain.coefficient(stage, canonical_word)',
                         'oracle_code_sha256': snapshot['so11_oracle.py'],
                         'natural_homotopy_code_sha256': snapshot['so11_algebra.py']}
    packet = {'task_id': 'SO11-j36-S6-d3', 'group': 'SO(11)', 'level': 36,
              'source_definition': source_definition, 'dual': dual, 'adjoint_checks': adjoint_checks,
              'code_snapshot': snapshot,
              'correction_relations_sha256': sha256((work / 'generated-correction-relations.json').read_bytes()).hexdigest(),
              'lower_relations_sha256': sha256((work / 'generated-lower-relations.json').read_bytes()).hexdigest(),
              'contractions': contractions, 'first_correction': correction, 'terminal': terminal,
              'native_correction_recipes': {
                  'O0': 'h_source(Pfaffian_degree_15)',
                  'O1': 'h_tree(sum_j correction_coefficients[j] * relation[j] - Q1 O0)',
                  'O2': '-h_tree(Q1 O1)', 'O3': '-h_tree(Q1 O2)',
                  'identity': 'Q(O0+hbar O1+hbar^2 O2+hbar^3 O3)=hbar^3 third_coordinate S^6',
                  'higher_bare_kernels': 'Every cochain has one second jet and otherwise first jets: r+1 inputs have at most r+2 flavour slots, which is less than 3r for r>=2. Every arbitrary homogeneous correction at the same native charges and length has the same total excess one.'},
              'all_homogeneous_corrections_retained': True,
              'no_task_specific_answer_inputs': True}
    write(work / 'certificate.json', packet)
    if verify:
        def independent_check():
            subprocess.run([sys.executable, str(verifier), '--sources', str(sources.resolve()),
                            '--certificate', str(work / 'certificate.json'),
                            '--output', str(work / 'INDEPENDENT_CHECK.json')], check=True)
            result = json.loads((work / 'INDEPENDENT_CHECK.json').read_bytes())
            assert result['status'] == 'passed'
            return result
        stage('independent_complete_certificate_check', independent_check)
    if snapshot != {name: sha256((HERE / name).read_bytes()).hexdigest() for name in files}:
        raise RuntimeError('Production code changed during the run; no accepted receipt can be issued')
    receipt = {'status': 'passed' if verify else 'computed_pending_independent_review',
               'mode': mode, 'stages': stages,
               'certificate_sha256': sha256((work / 'certificate.json').read_bytes()).hexdigest(),
               'third_coordinate': contractions['third_coordinate'],
               'independent_decisive_review': 'passed' if verify else 'pending',
               'code_snapshot': snapshot}
    if verify:
        receipt['independent_check_sha256'] = sha256((work / 'INDEPENDENT_CHECK.json').read_bytes()).hexdigest()
    write(work / 'RECEIPT.json', receipt)
    return receipt


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sources', type=Path, required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--mode', choices=('baseline', 'optimized'), default='optimized')
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--development-only', action='store_true',
                        help='Construct a draft packet without claiming independent acceptance')
    args = parser.parse_args()
    print(json.dumps(run(args.sources, args.work, args.mode, args.workers,
                         verify=not args.development_only)), flush=True)
