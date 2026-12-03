"""Complete quotient frames and all56 finite-relation rows, with no answer data."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
import sys

from bootstrap import HERE, native
native()
sys.path.insert(0, str(HERE.parent / 'native_solver_20261204'))
from flint import fmpq_mat
from cartan import matrix as cartan_matrix, quotient_basis
from cyclic_relations import CyclicDressedRelation
from path_inventory import inventory
from orthogonal_glueball_first_pair import PHI, GHOSTS, orientations
from orthogonal_glueball_third_pair import decode
from rank_four_lowered_replay import terminal
from mixed_incoming import so_canon
from so11_algebra import commuting_norm


def matrix_json(matrix):
    return [[str(matrix[i, j]) for j in range(matrix.ncols())] for i in range(matrix.nrows())]


def pivots(matrix):
    reduced, rank = matrix.rref()
    return [next(j for j in range(reduced.ncols()) if reduced[i, j]) for i in range(rank)]


def invariant_frame(power):
    weight = (power - 2, power - 2, 2, 2, 2)
    basis = quotient_basis(weight)
    all_rows, blocks = [], []
    for lower, upper in ((1, 0), (3, 2), (4, 3)):
        shifted = list(weight)
        shifted[lower] -= 1
        shifted[upper] += 1
        other = quotient_basis(tuple(shifted))
        index = {word: i for i, word in enumerate(other)}
        rows = [[0] * len(basis) for _ in other]
        for column, word in enumerate(basis):
            for position, trace in enumerate(word):
                if not trace[lower] or (upper < 2 and trace[upper]):
                    continue
                changed = list(trace)
                changed[lower] -= 1
                changed[upper] += 1
                sign, value = commuting_norm(word[:position] + (tuple(changed),) + word[position + 1:])
                if sign:
                    rows[index[value]][column] += sign * trace[lower]
        all_rows.extend(rows)
        blocks.append({'source_slot': lower, 'target_slot': upper, 'weight': shifted,
                       'basis': other, 'matrix': rows})
    reduced, rank = fmpq_mat(all_rows).rref()
    columns = [next(j for j in range(len(basis)) if reduced[i, j]) for i in range(rank)]
    free = [j for j in range(len(basis)) if j not in columns]
    kernel = fmpq_mat(len(basis), len(free))
    for k, j in enumerate(free):
        kernel[j, k] = 1
        for i, column in enumerate(columns):
            kernel[column, k] = -reduced[i, j]
    assert fmpq_mat(all_rows) * kernel == fmpq_mat(len(all_rows), len(free))
    return basis, free, kernel, {'weight': weight, 'basis': basis,
                                'coordinate_frame': free, 'kernel': matrix_json(kernel),
                                'raising_blocks': blocks, 'raising_rank': rank}


@lru_cache(None)
def trace_choices(weight):
    return orientations(tuple(letter for letter, count in zip(GHOSTS + PHI, weight)
                              for _ in range(count)))


def ordered_words(basis, selected=None):
    answer = {}
    indices = range(len(basis)) if selected is None else selected
    for index in indices:
        for raw in product(*(trace_choices(trace) for trace in basis[index])):
            sign, canonical = so_canon(raw)
            if not sign or canonical in answer:
                continue
            orientation, section = terminal(canonical)
            assert orientation and section == basis[index]
            answer[canonical] = index, orientation
    return answer


def finite_relations(power, colours, dual):
    metadata = inventory(power, 2, colours)
    assert metadata['ghost_capacity_defect'] == 2 and len(metadata['rows']) == 56
    basis = quotient_basis((power - 2, power - 2, 2, 2, 2))
    rows = []
    for entry in metadata['rows']:
        relation = CyclicDressedRelation(power, entry['spec'])
        assert relation.pf_degree == entry['pfaffian_degree'] > colours
        coordinates = [str(relation.cartan(word)) for word in basis]
        score = sum(Fraction(c) * relation.coefficient(tuple(tuple(trace) for trace in word))
                    for word, c in dual['scores'])
        rows.append({'index': entry['native_core_index'], 'spec': entry['spec'],
                     'additional_identical_pm_paths': power - 6,
                     'pfaffian_degree': relation.pf_degree,
                     'cartan': coordinates, 'second_score': str(score)})
        relation.clear()
    coordinates = fmpq_mat([row['cartan'] for row in rows])
    scores = fmpq_mat([[row['second_score']] for row in rows])
    chosen = pivots(coordinates.transpose())
    columns = pivots(coordinates)
    minor = fmpq_mat([[coordinates[i, j] for j in columns] for i in chosen])
    functional = minor.solve(fmpq_mat([[scores[i, 0]] for i in chosen]))
    assert all(sum(coordinates[i, j] * functional[k, 0] for k, j in enumerate(columns)) == scores[i, 0]
               for i in range(coordinates.nrows()))
    change = cartan_matrix(power)
    in_traces = [sum(change[i, j] * functional[k, 0] for k, j in enumerate(columns))
                 for i in range(len(basis))]
    corrected = Counter({decode(word): Fraction(c) for word, c in dual['scores']})
    relevant = [i for i, coefficient in enumerate(in_traces) if coefficient]
    for word, (index, sign) in ordered_words(basis, relevant).items():
        corrected[word] -= sign * Fraction(str(in_traces[index]))
    corrected = {word: coefficient for word, coefficient in corrected.items() if coefficient}
    reduced, rank = coordinates.transpose().rref()
    homogeneous = []
    for free in range(len(rows)):
        if free in chosen:
            continue
        vector = [Fraction() for _ in rows]
        vector[free] = 1
        for index, chosen_row in enumerate(chosen):
            vector[chosen_row] = -Fraction(str(reduced[index, free]))
        row = fmpq_mat([[str(value) for value in vector]])
        assert row * coordinates == fmpq_mat(1, len(basis))
        assert row * scores == fmpq_mat(1, 1)
        homogeneous.append([str(value) for value in vector])
    output = {'power': power, 'colours': colours, 'metadata': metadata, 'rows': rows,
              'complete_stable_quotient_basis': basis,
              'complete_stable_quotient_dimension': len(basis),
              'cartan_change': matrix_json(change),
              'relation_coordinate_rank': rank,
              'selected_rows': chosen, 'selected_columns': columns,
              'minor_determinant': str(minor.det()),
              'cartan_functional': [str(functional[k, 0]) for k in range(functional.nrows())],
              'ordered_functional': [str(value) for value in in_traces],
              'homogeneous_recipe_kernel': homogeneous,
              'all_56_residuals_zero': True,
              'complete_relation_descent_proof': 'SFT_STRAIGHTENING.md, all raw finite relations modulo finite-ideal path straightening; full projected dual chain.',
              'lower_whole_weight_relations': [0, 0]}
    return output, corrected


def solve_correction(relations, first_trace):
    coordinates = fmpq_mat([row['cartan'] for row in relations['rows']])
    change = fmpq_mat(relations['cartan_change'])
    first = fmpq_mat([[str(value) for value in first_trace]])
    cartan = first * change
    selected, columns = relations['selected_rows'], relations['selected_columns']
    minor = fmpq_mat([[coordinates[i, j] for j in columns] for i in selected])
    selected_values = fmpq_mat([[cartan[0, j] for j in columns]])
    weights = selected_values * minor.inv()
    chosen_rows = fmpq_mat([[coordinates[i, j] for j in range(coordinates.ncols())] for i in selected])
    assert weights * chosen_rows == cartan, 'The generated source has no first continuation in the complete finite relation quotient.'
    correction = sum(Fraction(str(weights[0, i])) * Fraction(relations['rows'][j]['second_score'])
                     for i, j in enumerate(selected))
    return {'selected_rows': selected, 'coefficients': [str(weights[0, i]) for i in range(len(selected))],
            'complete_first_cartan': [str(cartan[0, j]) for j in range(cartan.ncols())],
            'complete_first_trace': [str(value) for value in first_trace],
            'finite_correction_pairing': str(correction),
            'full_coordinate_equality': True,
            'all_homogeneous_freedom_retained': True}
