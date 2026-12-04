#!/usr/bin/env python3
"""The complete quadratic SO(7) physical normalization channel."""
from channel import *
from independent import compact_generators
import sympy as sp


def complete_words(weight, length):
    answer = set()
    for content in contents(weight, length):
        for word in multitraces_with_content(content):
            sign, value = canonical(word)
            if sign:
                answer.add(value)
    return sorted(answer)


def main():
    colour = compact_generators()
    sources = [canonical_expr({(((0, 0, (i,)), (0, 0, tuple(j for j in range(3) if j != i))),): (-1)**i})
               for i in range(3)]
    scalar = {complete_words((0, 0, 1, 1, 1), 3)[0]: 1}
    gaugino = {complete_words((1, 1, 0, 0, 0), 2)[0]: 1}
    assert len(complete_words((1, 1, 0, 0, 0), 1)) == 0
    assert len(complete_words((0, 0, 1, 1, 1), 2)) == 3
    target = [scalar, gaugino]
    source_gram, _ = gram(sources, label='SO7 calibration source')
    target_gram, _ = gram(target, label='SO7 calibration target')
    assert source_gram == 21 * fmpq_mat([[int(i == j) for j in range(3)] for i in range(3)])
    assert target_gram == fmpq_mat([[fmpq(105, 4), 0], [0, 21]])
    classical = coordinates(target, [q(row) for row in sources])
    first = coordinates(target, [quantum(row) for row in sources])
    assert classical == fmpq_mat([[2, 2, 2], [0, 0, 0]])
    assert first == fmpq_mat([[0, 0, 0], [-10, -10, -10]])
    radial = source_gram.inv() * classical.transpose() * target_gram
    assert radial == fmpq_mat([[fmpq(5, 2), 0]] * 3)
    eigenvalue = sum((radial * classical)[i, i] for i in range(3))
    assert eigenvalue == 15
    g = sp.Symbol('g_YM', real=True)
    physical = g * sp.Matrix([[2, 2, 2], [0, 0, 0]]) / (4 * sp.pi) - sp.I * g**2 * sp.Matrix([[0, 0, 0], [-10, -10, -10]]) / (32 * sp.pi**2)
    metric = sp.diag(sp.Rational(105, 4), 21)
    protected = sp.Matrix([sp.I * g / (2 * sp.pi), 1])
    long = sp.Matrix([1, 5 * sp.I * g / (8 * sp.pi)])
    assert sp.simplify((protected.conjugate().T * metric * long)[0]) == 0
    assert physical == sp.Matrix.hstack(*(g * long / (2 * sp.pi) for _ in range(3)))
    assert sp.simplify(physical.conjugate().T * metric * protected) == sp.zeros(3, 1)
    loop = 2 * 128 / g**2 * (g**2 / (64 * sp.pi**2))**2 * sp.pi**2 * sp.Rational(1, 2) * 5
    assert sp.simplify(loop) == 5 * g**2 / (32 * sp.pi**2)
    write(HERE / 'calibration_receipt.json', {
        'passed': True, 'gauge_group': 'SO(7)', 'compact_colour': colour,
        'source_rows': export_rows(sources), 'target_rows': export_rows(target),
        'source_gram': export_matrix(source_gram), 'target_gram': export_matrix(target_gram),
        'native_classical': export_matrix(classical), 'native_first_quantum': export_matrix(first),
        'classical_radial_adjoint': export_matrix(radial),
        'classical_nonzero_squared_singular_value': str(eigenvalue),
        'Konishi_leading_anomalous_dimension': '15*g_YM**2/(8*pi**2)',
        'physical_first_quantum_multiplier': '-i*g_YM**2/(32*pi**2)',
        'point_split_covariant_bilinear_residue_magnitude': str(sp.simplify(loop)),
        'physical_matrix': [[str(value) for value in physical.row(i)] for i in range(2)],
        'protected_direction': [str(value) for value in protected],
        'long_direction': [str(value) for value in long]})
    print('SO7 complete quadratic calibration passed.', flush=True)


if __name__ == '__main__':
    main()
