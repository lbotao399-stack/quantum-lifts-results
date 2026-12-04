#!/usr/bin/env python3
"""Exact SO(7) first-differential harmonic channel; no multiplet claim here.

All classical incoming columns are retained.  Finite trace identities are the
radical of the positive free radial form.  The quantum map is then projected
with that form, rather than evaluated on a chosen representative alone.
"""
from wick import *
from functools import reduce
from fortuity.full.q1 import Q1_multi


def zero(matrix):
    return not any(matrix[i, j] for i in range(matrix.nrows()) for j in range(matrix.ncols()))


def select(matrix, rows, columns):
    return fmpq_mat([[matrix[i, j] for j in columns] for i in rows])


def pivots(matrix):
    reduced, rank = matrix.rref()
    return [next(j for j in range(reduced.ncols()) if reduced[i, j])
            for i in range(rank)]


def kernel(matrix):
    values = []
    for i in range(matrix.nrows()):
        denominators = [int(matrix[i, j].denominator) for j in range(matrix.ncols())]
        common = math.lcm(*denominators)
        values.append([int(matrix[i, j] * common) for j in range(matrix.ncols())])
    integer = fmpz_mat(values)
    result, dimension = integer.nullspace()
    result = select(fmpq_mat(result), range(matrix.ncols()), range(dimension))
    assert zero(matrix * result)
    return result


def stack(*matrices):
    return fmpq_mat([[matrix[i, j] for j in range(matrix.ncols())]
                     for matrix in matrices for i in range(matrix.nrows())])


def coordinates(rows, images):
    words = sorted({word for row in rows + images for word in row})
    left = fmpq_mat([[row.get(word, 0) for row in rows] for word in words])
    right = fmpq_mat([[row.get(word, 0) for row in images] for word in words])
    indices = pivots(left.transpose())
    assert len(indices) == len(rows)
    coefficients = select(left, indices, range(len(rows))).inv() * select(
        right, indices, range(len(images)))
    assert left * coefficients == right
    return coefficients


def quantum(row):
    result = Counter()
    for word, coefficient in row.items():
        for target, value in Q1_multi(word, 7, group='SO_odd').items():
            result[target] += coefficient * value
    result = canonical_expr(result)
    # The imported trace reconnection uses kappa=1.  In the existing physical
    # tr(T_A T_B)=delta_AB convention the SO completeness coefficient is 1/2.
    return {word: fmpq(value, 2) for word, value in result.items()}


def load_sector(name):
    data = read(HERE / (name + '.json.gz'))
    return import_rows(data['rows']), import_matrix(data['gram'])


def harmonic(gram_matrix, equations):
    entire = kernel(equations)
    induced = entire.transpose() * gram_matrix * entire
    independent = pivots(induced)
    answer = select(entire, range(entire.nrows()), independent)
    metric = answer.transpose() * gram_matrix * answer
    assert metric.rank() == len(independent)
    assert zero(equations * answer)
    return answer, metric


def primitive_column(column):
    common = math.lcm(*(int(column[i, 0].denominator) for i in range(column.nrows())))
    integer = [int(column[i, 0] * common) for i in range(column.nrows())]
    divisor = math.gcd(*integer)
    if next(value for value in integer if value) < 0:
        divisor = -divisor
    return fmpq_mat([[value // divisor] for value in integer])


def consistent_solution(matrix, right):
    columns = pivots(matrix)
    rows = pivots(select(matrix, range(matrix.nrows()), columns).transpose())
    answer = fmpq_mat(matrix.ncols(), right.ncols())
    values = select(matrix, rows, columns).inv() * select(right, rows, range(right.ncols()))
    for i, index in enumerate(columns):
        for j in range(right.ncols()):
            answer[index, j] = values[i, j]
    assert matrix * answer == right
    return answer


def combine(rows, column):
    result = Counter()
    for i, row in enumerate(rows):
        for word, coefficient in row.items():
            result[word] += int(column[i, 0]) * coefficient
    return {word: value for word, value in result.items() if value}


def main():
    source, source_gram = load_sector('source')
    predecessor, predecessor_gram = load_sector('source_incoming')
    successor, successor_gram = load_sector('source_outgoing')
    target, target_gram = load_sector('target')
    target_predecessor, target_predecessor_gram = load_sector('target_incoming')
    incoming = coordinates(source, [q(row) for row in predecessor])
    outgoing = coordinates(successor, [q(row) for row in source])
    target_incoming = coordinates(target, [q(row) for row in target_predecessor])
    assert all(not q(row) for row in target)
    assert zero(outgoing * incoming)
    assert zero(source_gram * incoming * kernel(predecessor_gram))
    assert zero(successor_gram * outgoing * kernel(source_gram))
    assert zero(target_gram * target_incoming * kernel(target_predecessor_gram))
    source_harmonic, source_metric = harmonic(source_gram, stack(
        successor_gram * outgoing, incoming.transpose() * source_gram))
    target_harmonic, target_metric = harmonic(target_gram, target_incoming.transpose() * target_gram)
    raw_quantum = coordinates(target, [quantum(row) for row in source])
    # The first quantum map has to descend through every finite identity and
    # every classical incoming direction, before taking its cohomology map.
    assert zero(target_gram * raw_quantum * kernel(source_gram))
    assert zero(target_harmonic.transpose() * target_gram * raw_quantum * incoming)
    induced = target_metric.inv() * target_harmonic.transpose() * target_gram * raw_quantum * source_harmonic
    radial = source_metric.inv() * induced.transpose() * target_metric
    assert induced.rank() == 1
    laplacian = radial * induced
    nonzero = sum(laplacian[i, i] for i in range(laplacian.nrows()))
    assert zero(laplacian * laplacian - nonzero * laplacian)
    direction = next(j for j in range(radial.ncols()) if any(radial[i, j] for i in range(radial.nrows())))
    fortuitous = primitive_column(source_harmonic * select(radial, range(radial.nrows()), [direction]))
    lifted = target_harmonic * target_metric.inv() * target_harmonic.transpose() * target_gram * raw_quantum * fortuitous
    source_norm = (fortuitous.transpose() * source_gram * fortuitous)[0, 0]
    target_norm = (lifted.transpose() * target_gram * lifted)[0, 0]
    assert target_norm / source_norm == nonzero
    # All exact order-g source admixtures, including the whole homogeneous
    # kernel, are retained before choosing the free-metric orthogonal one.
    source_correction_equation = target_gram * target_incoming
    source_correction_kernel = kernel(source_correction_equation)
    source_correction_rhs = target_gram * (raw_quantum * fortuitous - lifted)
    source_correction = consistent_solution(stack(
        source_correction_equation,
        source_correction_kernel.transpose() * target_predecessor_gram), stack(
        source_correction_rhs,
        fmpq_mat(source_correction_kernel.ncols(), 1)))
    assert zero(source_correction_kernel.transpose() * target_predecessor_gram * source_correction)
    # Radial matching of the target also needs its complete length-nine
    # scalar admixture.  Its two omitted coordinate directions are precisely
    # the stored finite-rank radical, not a chosen subset of physical states.
    target_correction_rhs = raw_quantum.transpose() * target_gram * lifted - nonzero * source_gram * fortuitous
    target_correction = consistent_solution(outgoing.transpose() * successor_gram,
                                            target_correction_rhs)
    record = {
        'passed': True,
        'scope': 'Exact physical free-metric first-differential channel. Full superconformal multiplet gate is not asserted by this file.',
        'source_stable_dimension': len(source),
        'source_finite_dimension': source_gram.rank(),
        'source_incoming_stable_dimension': len(predecessor),
        'source_outgoing_stable_dimension': len(successor),
        'source_cohomology_dimension': source_metric.nrows(),
        'target_stable_dimension': len(target),
        'target_finite_dimension': target_gram.rank(),
        'target_incoming_stable_dimension': len(target_predecessor),
        'target_cohomology_dimension': target_metric.nrows(),
        'source_incoming': export_matrix(incoming),
        'source_outgoing': export_matrix(outgoing),
        'target_incoming': export_matrix(target_incoming),
        'source_harmonic_columns': export_matrix(source_harmonic),
        'source_harmonic_metric': export_matrix(source_metric),
        'target_harmonic_columns': export_matrix(target_harmonic),
        'target_harmonic_metric': export_matrix(target_metric),
        'native_quantum_matrix_with_physical_SO_colour_coefficient': export_matrix(raw_quantum),
        'induced_quantum_matrix': export_matrix(induced),
        'radial_adjoint_matrix': export_matrix(radial),
        'nonzero_squared_singular_value': str(nonzero),
        'fortuitous_source_primitive_coefficients': export_matrix(fortuitous),
        'fortuitous_source_polynomial': export_rows([combine(source, fortuitous)])[0],
        'lifted_target_coefficients': export_matrix(lifted),
        'source_norm': str(source_norm),
        'target_norm': str(target_norm),
        'stable_source_cohomology_dimension': len(source) - incoming.rank() - outgoing.rank(),
        'source_order_g_mixing_coefficients_without_i_over_8pi': export_matrix(source_correction),
        'source_order_g_mixing_entire_homogeneous_kernel': export_matrix(source_correction_kernel),
        'target_order_g_mixing_coefficients_without_minus_i_over_8pi': export_matrix(target_correction),
        'target_order_g_mixing_entire_finite_radical': export_matrix(kernel(successor_gram)),
        'leading_anomalous_dimension_coefficient_without_g4_over_pi4': str(nonzero / 512),
    }
    write(HERE / 'channel_receipt.json', record)
    print(json.dumps({key: record[key] for key in (
        'passed', 'source_cohomology_dimension', 'target_cohomology_dimension',
        'nonzero_squared_singular_value', 'source_norm', 'target_norm')}, indent=2))


if __name__ == '__main__':
    main()
