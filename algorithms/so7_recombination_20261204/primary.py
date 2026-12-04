#!/usr/bin/env python3
"""Check the scalar parent of the SO(7) harmonic fortuitous source.

The native fermions (23,13,12) correspond to (psi_1,-psi_2,psi_3).
Replacing these by (bar_phi_1,-bar_phi_2,bar_phi_3) intertwines SU(3).
The remaining positive SO(6) roots act as
phi_i d/d(bar_phi_j) - phi_j d/d(bar_phi_i).
"""
from channel import *


def noncompact_r_raise(row, i, j):
    answer = Counter()
    for word, value in row.items():
        for t, trace in enumerate(word):
            for k, (a, b, indices) in enumerate(trace):
                if len(indices) != 2:
                    continue
                missing = next(s for s in range(3) if s not in indices)
                orientation = (-1)**missing
                if missing == j:
                    scalar, coefficient = i, orientation
                elif missing == i:
                    scalar, coefficient = j, -orientation
                else:
                    continue
                letter = (0, 0, (scalar,))
                sign, result = canonical(word[:t] + (trace[:k] + (letter,) + trace[k + 1:],) + word[t + 1:])
                if sign:
                    answer[result] += value * coefficient * sign
    return {word: value for word, value in answer.items() if value}


def special_gaugino_to_scalar(row, dotted, flavour):
    """The free special generator Sbar^{m,dot_alpha} lambda_dot_beta.

    The coefficient is -delta, as fixed in Kibe--van Leuven--Mathieson,
    Appendix D.  Its overall sign does not affect the primary condition.
    """
    answer = Counter()
    for word, value in row.items():
        preceding = 0
        for t, trace in enumerate(word):
            for k, letter in enumerate(trace):
                if letter == ((1, 0, ()) if dotted == 0 else (0, 1, ())):
                    scalar = (0, 0, (flavour,))
                    sign, result = canonical(word[:t] + (trace[:k] + (scalar,) + trace[k + 1:],) + word[t + 1:])
                    if sign:
                        answer[result] -= value * sign * (-1)**preceding
                preceding += int(is_ferm(letter))
    return {word: value for word, value in answer.items() if value}


def main():
    data = read(HERE / 'channel_receipt.json')
    source = import_rows([data['fortuitous_source_polynomial']])[0]
    assert all(sum(len(letter[2]) == 2 for trace in word for letter in trace) == 1 for word in source)
    roots = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        image = noncompact_r_raise(source, i, j)
        metric, receipt = gram([image], label=f'parent SO6 raising {i}{j}')
        roots.append({'indices': [i, j], 'polynomial': export_rows([image])[0],
                      'norm': str(metric[0, 0]), 'raw_word_count': len(image),
                      'wick_receipt': receipt})
        print('positive root', i, j, 'words', len(image), 'norm', metric[0, 0], flush=True)
        assert metric[0, 0] == 0
    target, target_gram = load_sector('target')
    harmonic_columns = import_matrix(data['target_harmonic_columns'])
    harmonic_rows = [combine(target, select(harmonic_columns, range(harmonic_columns.nrows()), [j]))
                     for j in range(harmonic_columns.ncols())]
    entire_primary_images = [special_gaugino_to_scalar(row, 0, 0) for row in harmonic_rows]
    entire_primary_gram, entire_primary_wick = gram(entire_primary_images, label='entire target primary equation')
    assert entire_primary_gram.rank() == 1
    whole_charges = read(HERE / 'complete_charges_receipt.json')
    shortest_target = next(item['target'] for item in whole_charges['slots'] if item['target']['length'] == 6)
    shortest_rows, _ = load_sector('whole_target_6')
    shortest_column = import_matrix(shortest_target['harmonic_columns'])
    shortest_image = special_gaugino_to_scalar(combine(shortest_rows, shortest_column), 0, 0)
    shortest_primary_gram, shortest_primary_wick = gram([shortest_image], label='pure glueball primary exclusion')
    assert shortest_primary_gram[0, 0] > 0
    target_column = primitive_column(import_matrix(data['lifted_target_coefficients']))
    target_row = combine(target, target_column)
    special = []
    for dotted, flavour in product(range(2), range(3)):
        image = special_gaugino_to_scalar(target_row, dotted, flavour)
        metric, receipt = gram([image], label=f'partner Sbar {dotted}{flavour}')
        special.append({'dotted': dotted, 'flavour': flavour,
                        'polynomial': export_rows([image])[0], 'norm': str(metric[0, 0]),
                        'raw_word_count': len(image), 'wick_receipt': receipt})
        print('special generator', dotted, flavour, 'words', len(image), 'norm', metric[0, 0], flush=True)
        assert metric[0, 0] == 0
    write(HERE / 'primary_receipt.json', {
        'passed': True,
        'scope': 'Leading scalar superconformal parent; all additional SO(6) raising conditions checked in the finite SO(7) quotient.',
        'parent_energy': '8', 'parent_R': ['2', '2', '2'],
        'parent_left_spin': '0', 'parent_right_spin': '0',
        'parent_norm': data['source_norm'],
        'source_Q_plus_coefficient_in_CFLT_fields': 'i',
        'source_shortening_parent_norm_ratio': '1',
        'positive_SO6_roots': roots,
        'complete_target_primary_equation_images': export_rows(entire_primary_images),
        'complete_target_primary_equation_gram': export_matrix(entire_primary_gram),
        'complete_target_primary_equation_wick_receipt': entire_primary_wick,
        'target_superconformal_primary_dimension': 1,
        'whole_physical_target_superconformal_primary_dimension': 1,
        'pure_glueball_special_image': export_rows([shortest_image])[0],
        'pure_glueball_special_norm': str(shortest_primary_gram[0, 0]),
        'pure_glueball_special_wick_receipt': shortest_primary_wick,
        'partner_special_generators': special,
        'partner_primitive_coefficients': export_matrix(target_column),
        'partner_polynomial': export_rows([target_row])[0]})


if __name__ == '__main__':
    main()
