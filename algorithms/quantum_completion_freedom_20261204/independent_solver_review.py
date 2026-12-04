#!/usr/bin/env python3
"""Independent exact SymPy check of the Fraction completion classifier.

Apply a nontrivial unimodular change of operator coordinates. Compare the
reported fibre and ambiguity dimensions with independently computed ranks,
check closure and the classical limit, and verify that normal_form removes
only a boundary while preserving the specified genuine mixing coordinate.
This checks the reference linear algebra, not native-sector completeness.
"""
from pathlib import Path
import hashlib
import importlib.util
import json
import sympy as s


def main():
    root = Path(__file__).resolve().parent
    path = root / 'finite_completion.py'
    spec = importlib.util.spec_from_file_location('finite_completion_review', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    transform = s.Matrix([[1, 2, 3, 5, 7], [0, 1, 11, 13, 17],
                          [0, 0, 1, 19, 23], [0, 0, 0, 1, 29], [0, 0, 0, 0, 1]])
    incoming = transform.inv() * s.Matrix([[0, 0], [1, 0], [0, 1], [0, 0], [0, 0]])
    outgoing = s.Matrix([[0, 0, 0, 0, 1]]) * transform
    reduction = s.Matrix([[1, 0, 0, 0, 0]]) * transform
    rows = lambda matrix: [[str(v) for v in matrix.row(i)] for i in range(matrix.rows)]
    problem = dict(complete_sector=True, operator_basis=['a', 'e1', 'e2', 'hZ', 'u'],
                   incoming_basis=['x1', 'x2'], outgoing_basis=['v'], classical_basis=['[a]'],
                   incoming=rows(incoming), outgoing=rows(outgoing), reduction=rows(reduction), target=[1])
    result = module.classify(problem)
    point = s.Matrix([s.Rational(v) for v in result['fixed_completion']])
    constraints = outgoing.col_join(reduction)
    assert outgoing * point == s.zeros(1, 1)
    assert reduction * point == s.ones(1, 1)
    assert outgoing * incoming == s.zeros(1, 2)
    assert reduction * incoming == s.zeros(1, 2)
    assert result['dimension']['quantum_class_ambiguity'] == 5 - constraints.rank() - incoming.rank() == 1
    for values in result['ambiguity_basis']:
        vector = s.Matrix([s.Rational(v) for v in values])
        assert constraints * vector == s.zeros(2, 1)
        assert incoming.row_join(vector).rank() == incoming.rank() + 1
    direction = s.Matrix([s.Rational(v) for v in result['ambiguity_basis'][0]])
    candidate = point + incoming[:, 0] * s.Rational(3, 7) - incoming[:, 1] * 11 + direction * s.Rational(5, 13)
    normalized = module.normal_form(problem, [str(v) for v in candidate])
    normal = s.Matrix([s.Rational(v) for v in normalized['normal_representative']])
    assert incoming.row_join(candidate - normal).rank() == incoming.rank()
    assert normalized['ambiguity_coordinates'] == ['5/13']
    receipt = {
        'review': 'Independent SymPy exact matrix checks of Fraction implementation after a nontrivial unimodular basis change',
        'status': 'passed', 'incoming_rank': incoming.rank(), 'joint_constraint_rank': constraints.rank(),
        'fibre_dimension': 5 - constraints.rank(), 'ambiguity_dimension': 1,
        'preserved_mixing_coordinate': '5/13',
        'source_sha256': hashlib.sha256(path.read_bytes()).hexdigest(),
    }
    (root / 'independent_solver_receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps(receipt))


if __name__ == '__main__':
    main()
