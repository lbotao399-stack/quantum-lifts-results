#!/usr/bin/env python3
"""Audit the exported physical channel without importing its solver.

This checks every exported Gram form for exact positive semidefiniteness,
the full harmonic equations and dimensions, every retained mixing freedom,
and the normalization arithmetic.  The separate package checker provides
the independent graph-traversal reconstruction of every raw Wick entry.
"""
from pathlib import Path
from fractions import Fraction
import gzip
import hashlib
import json

from flint import fmpq, fmpq_mat

ROOT = Path(__file__).resolve().parents[3]
PACKAGE = ROOT / 'algorithms/so7_recombination_20261204'
CHECKS = []


def require(condition, description):
    assert condition, description
    CHECKS.append(description)


def load(name):
    path = PACKAGE / name
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if name.endswith('.gz') else data)


def matrix(value):
    return fmpq_mat(value)


def vanishes(value):
    return all(value[i, j] == 0 for i in range(value.nrows())
               for j in range(value.ncols()))


def vertical(*values):
    return matrix([[value[i, j] for j in range(value.ncols())]
                   for value in values for i in range(value.nrows())])


def positive_semidefinite(value):
    """Exact symmetric elimination with a positive diagonal pivot."""
    require(value == value.transpose(), 'symmetric Gram form')
    remaining = [[value[i, j] for j in range(value.ncols())]
                 for i in range(value.nrows())]
    positive = 0
    while remaining:
        n = len(remaining)
        for i in range(n):
            require(remaining[i][i] >= 0, 'nonnegative exact Schur diagonal')
        pivot = next((i for i in range(n) if remaining[i][i]), None)
        if pivot is None:
            require(not any(x for row in remaining for x in row),
                    'zero Schur diagonal has zero entire remainder')
            break
        rest = [i for i in range(n) if i != pivot]
        diagonal = remaining[pivot][pivot]
        remaining = [[remaining[i][j] - remaining[i][pivot]
                      * remaining[pivot][j] / diagonal
                      for j in rest] for i in rest]
        positive += 1
    return positive


def main():
    sectors = {name: load(name + '.json.gz') for name in
               ('source', 'source_incoming', 'source_outgoing',
                'target', 'target_incoming', 'whole_source_5',
                'whole_target_6', 'whole_source_6', 'whole_target_7')}
    forms = {name: matrix(data['gram']) for name, data in sectors.items()}
    positive_ranks = {name: positive_semidefinite(value)
                      for name, value in forms.items()}
    receipt = load('channel_receipt.json')
    primary = load('primary_receipt.json')
    calibration = load('calibration_receipt.json')
    independent = load('independent_receipt.json')
    complete = load('complete_charges_receipt.json')
    execution = load('execution_receipt.json')
    require(execution['passed'] is True and execution['status'] == 'complete',
            'complete frozen-source replay passed')
    for item in execution['files']:
        require(hashlib.sha256((PACKAGE / item['path']).read_bytes()).hexdigest() == item['sha256'],
                'frozen execution source/output hash: ' + item['path'])
    require(independent['passed'] is True, 'independent all-entry Wick receipt passes')
    require(all(item['all_raw_hashes_equal'] for item in independent['complete_matrices']),
            'every raw Wick matrix independently reproduced')
    require({item['sector'] for item in independent['complete_matrices']} == set(sectors),
            'all nine complete sectors independently reproduced')

    gs, gt = forms['source'], forms['target']
    gi, go, gti = (forms[name] for name in
                   ('source_incoming', 'source_outgoing', 'target_incoming'))
    incoming = matrix(receipt['source_incoming'])
    outgoing = matrix(receipt['source_outgoing'])
    tin = matrix(receipt['target_incoming'])
    hs = matrix(receipt['source_harmonic_columns'])
    ht = matrix(receipt['target_harmonic_columns'])
    ms = matrix(receipt['source_harmonic_metric'])
    mt = matrix(receipt['target_harmonic_metric'])
    q = matrix(receipt['native_quantum_matrix_with_physical_SO_colour_coefficient'])
    d = matrix(receipt['induced_quantum_matrix'])
    adjoint = matrix(receipt['radial_adjoint_matrix'])
    source = matrix(receipt['fortuitous_source_primitive_coefficients'])
    target = matrix(receipt['lifted_target_coefficients'])
    require(vanishes(outgoing * incoming), 'full classical differential squares to zero')
    require(34 - incoming.rank() - outgoing.rank() == 0,
            'stable source cohomology is zero')
    require(vanishes(go * outgoing * hs), 'every physical outgoing source equation')
    require(vanishes(incoming.transpose() * gs * hs),
            'every incoming source radial-adjoint equation')
    require(vanishes(tin.transpose() * gt * ht),
            'all 89 incoming target radial-adjoint equations')
    require(ms == hs.transpose() * gs * hs and mt == ht.transpose() * gt * ht,
            'exported harmonic metrics are induced physical forms')
    source_equations = vertical(go * outgoing, incoming.transpose() * gs)
    require(gs.ncols() - source_equations.rank() - (gs.ncols() - positive_ranks['source']) == 1,
            'entire physical source harmonic dimension is one')
    require(gt.ncols() - (tin.transpose() * gt).rank()
            - (gt.ncols() - positive_ranks['target']) == 2,
            'entire physical target harmonic dimension is two')
    require(mt * d == ht.transpose() * gt * q * hs,
            'full physical harmonic first-map equation')
    require(ms * adjoint == d.transpose() * mt,
            'full physical radial-adjoint equation')
    require(vanishes(ht.transpose() * gt * q * incoming),
            'first differential annihilates every classical source boundary')
    require(d.rank() == 1, 'first differential rank is exactly one')
    norm_s = (source.transpose() * gs * source)[0, 0]
    norm_t = (target.transpose() * gt * target)[0, 0]
    ratio = fmpq('42437503085796/8700415273343')
    require(norm_s > 0 and norm_t > 0, 'source and partner have positive physical norms')
    require(norm_s == fmpq(receipt['source_norm']) and norm_t == fmpq(receipt['target_norm']),
            'reported norms reproduce direct full-matrix contractions')
    require(norm_t / norm_s == ratio, 'exact squared physical singular value')
    require(adjoint * d == matrix([[ratio]]), 'source effective Laplacian')
    require(vanishes((d * adjoint) * (d * adjoint) - ratio * (d * adjoint)),
            'complete two-dimensional target effective Laplacian')
    require(ratio / 512 == fmpq('10609375771449/1113653154987904'),
            'CFLT g^4 anomalous-dimension coefficient arithmetic')

    source_correction = matrix(receipt['source_order_g_mixing_coefficients_without_i_over_8pi'])
    source_freedom = matrix(receipt['source_order_g_mixing_entire_homogeneous_kernel'])
    correction_equation = gt * tin
    require(correction_equation * source_correction == gt * (q * source - target),
            'entire target-exact quantum image has a classical preimage')
    require(vanishes(correction_equation * source_freedom),
            'all exported source homogeneous freedoms solve the equations')
    require(source_freedom.rank() == 51
            and correction_equation.ncols() - correction_equation.rank() == 51,
            'source homogeneous family is complete, dimension 51')
    require(vanishes(source_freedom.transpose() * gti * source_correction),
            'stated free-metric representative lies in the complete affine family')
    target_correction = matrix(receipt['target_order_g_mixing_coefficients_without_minus_i_over_8pi'])
    target_freedom = matrix(receipt['target_order_g_mixing_entire_finite_radical'])
    require(outgoing.transpose() * go * target_correction
            == q.transpose() * gt * target - ratio * gs * source,
            'entire radial target correction equation')
    require(vanishes(go * target_freedom) and target_freedom.rank() == 2
            and go.ncols() - positive_ranks['source_outgoing'] == 2,
            'target correction freedoms are exactly the full finite radical')
    require((outgoing.transpose() * go).rank() == positive_ranks['source_outgoing'],
            'no additional physical target correction kernel is omitted')

    # One fermion per source monomial makes its free Wick sign identical to
    # that after replacing this fermion by its anti-scalar parent letter.
    # Both elementary norms are one in the pinned physical convention.
    for row in sectors['source']['rows']:
        for _, word in row:
            letters = [letter for trace in word for letter in trace]
            require(len(letters) == 8 and all(a == b == 0 for a, b, _ in letters),
                    'source parent replacement has exactly eight undifferentiated fields')
            require(sum(len(indices) == 2 for _, _, indices in letters) == 1
                    and sum(len(indices) == 1 for _, _, indices in letters) == 7,
                    'one-fermion-to-anti-scalar replacement preserves every Wick contraction')
    require(primary['source_Q_plus_coefficient_in_CFLT_fields'] == 'i'
            and primary['source_shortening_parent_norm_ratio'] == '1',
            'literal CFLT parent phase and norm ratio, without a supercharge rescaling')
    require(len(primary['positive_SO6_roots']) == 3
            and all(item['norm'] == '0' and item['raw_word_count'] == 0
                    for item in primary['positive_SO6_roots']),
            'all additional positive SO6 root polynomials vanish identically')
    require(len(primary['partner_special_generators']) == 6
            and all(item['norm'] == '0' for item in primary['partner_special_generators']),
            'every possibly nonzero special-supercharge action has zero physical norm')
    primary_form = matrix(primary['complete_target_primary_equation_gram'])
    require(positive_semidefinite(primary_form) == 1 and primary_form.ncols() == 2,
            'entire length-eight target has exactly one possible primary line')
    require(vanishes(primary_form * d),
            'the actual induced image is the unique target primary line')
    require(fmpq(primary['pure_glueball_special_norm']) > 0
            and primary['whole_physical_target_superconformal_primary_dimension'] == 1,
            'the other physical length has no additional primary partner')
    require(matrix(calibration['source_gram']) == 21 * matrix([[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
            'complete quadratic SO7 source normalization')
    require(matrix(calibration['target_gram']) == matrix([['105/4', '0'], ['0', '21']]),
            'complete quadratic SO7 target normalization')
    require(matrix(calibration['native_classical']) == matrix([[2, 2, 2], [0, 0, 0]])
            and matrix(calibration['native_first_quantum']) == matrix([[0, 0, 0], [-10, -10, -10]]),
            'SO Fierz one-half is retained in the calibrated native map')
    require(calibration['physical_first_quantum_multiplier'] == '-i*g_YM**2/(32*pi**2)',
            'same calibrated physical supercharge coefficient')

    source_names = {5: 'whole_source_5', 6: 'whole_source_6',
                    7: 'target_incoming', 8: 'source'}
    target_names = {6: 'whole_target_6', 7: 'whole_target_7',
                    8: 'target', 9: 'source_outgoing'}
    source_slots, target_slots = {}, {}
    for slot in complete['slots']:
        sr, tr = slot['source'], slot['target']
        length = sr['length']
        sg, tg = forms[source_names[length]], forms[target_names[length + 1]]
        si, so = matrix(sr['incoming']), matrix(sr['outgoing'])
        sh, th = matrix(sr['harmonic_columns']), matrix(tr['harmonic_columns'])
        equations = vertical(tg * so, si.transpose() * sg)
        require(vanishes(so * si), f'complete length-{length} classical square')
        require(vanishes(equations * sh), f'complete length-{length} harmonic equations')
        require(vanishes(so.transpose() * tg * th),
                f'complete length-{length + 1} target adjoint equations')
        require(sg.ncols() - equations.rank() - (sg.ncols() - sg.rank()) == sh.ncols(),
                f'complete length-{length} source harmonic dimension')
        require(tg.ncols() - (so.transpose() * tg).rank()
                - (tg.ncols() - tg.rank()) == th.ncols(),
                f'complete length-{length + 1} target harmonic dimension')
        require(sh.transpose() * sg * sh == matrix(sr['harmonic_metric'])
                and th.transpose() * tg * th == matrix(tr['harmonic_metric']),
                f'complete length-{length} physical induced metrics')
        source_slots[length] = sg, sh, si
        target_slots[length + 1] = tg, th
    require([source_slots[length][1].ncols() for length in range(5, 9)] == [0, 2, 0, 1],
            'all source physical charge slots included')
    require([target_slots[length][1].ncols() for length in range(6, 10)] == [1, 0, 2, 0],
            'all target physical charge slots included')
    for block in complete['first_quantum_length_blocks']:
        if block.get('target_absent'):
            require(block['length'] == 5 and block['rank'] == 0,
                    'only the empty length-five target is omitted')
            continue
        length = block['length']
        sg, sh, si = source_slots[length]
        tg, th = target_slots[length]
        raw = matrix(block['raw_first_quantum'])
        pairing = th.transpose() * tg * raw * sh
        require(pairing == matrix(block['induced_pairing']),
                f'complete length-{length} first pairing')
        require(pairing.rank() == (1 if length == 8 else 0),
                f'complete length-{length} first-map rank')
        require(vanishes(th.transpose() * tg * raw * si),
                f'complete length-{length} first map kills all boundaries')
    require(complete['complete_first_quantum_rank'] == 1,
            'whole physical charge map has rank one')

    names = ['channel.py', 'primary.py', 'calibration.py', 'independent.py',
             'wick.cpp', 'wick_independent.cpp', 'channel_receipt.json',
             'primary_receipt.json', 'calibration_receipt.json',
             'independent_receipt.json', 'complete_charges.py',
             'complete_charges_receipt.json', 'execution_receipt.json'] + [name + '.json.gz' for name in sectors]
    result = {'passed': True, 'checks': len(CHECKS),
              'positive_gram_ranks': positive_ranks,
              'source_harmonic_dimension': 1, 'target_harmonic_dimension': 2,
              'complete_source_harmonic_dimensions_by_length': [0, 2, 0, 1],
              'complete_target_harmonic_dimensions_by_length': [1, 0, 2, 0],
              'first_differential_rank': 1,
              'squared_singular_value': str(ratio),
              'source_homogeneous_dimension': 51, 'target_radical_dimension': 2,
              'scope': 'Independent exact linear-algebra, positivity and normalization audit; the accompanying review separately assesses the physical current bridge.',
              'source_sha256': {name: hashlib.sha256((PACKAGE / name).read_bytes()).hexdigest()
                                for name in names}}
    path = Path(__file__).with_name('2026-12-04-so7-recombination-check.json')
    path.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: value for key, value in result.items() if key != 'source_sha256'}, indent=2))


if __name__ == '__main__':
    main()
