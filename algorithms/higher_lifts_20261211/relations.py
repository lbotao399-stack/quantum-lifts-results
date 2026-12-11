"""Native higher-scalar Pfaffian coefficients on the complete SFT cores.

This extends the already public literal marked/unmarked-path evaluator.
Scalar differentiation contracts the invariant determinant tensor; it is
not an idempotent acting on the native cochain space. All dotted-weight
components are retained.
"""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PUBLIC = HERE.parent / 'structural_reduction_20261204'
sys.path.insert(0, str(PUBLIC))
from dressed_relations import DressedRelation, core_specs
from orthogonal_glueball_first_pair import PfaffianCoefficient


class HigherScalarRelation(DressedRelation):
    def __init__(self, power, scalar_grade, spec):
        if not 2 <= scalar_grade <= 7 or power < scalar_grade + 4:
            raise ValueError('The native radix-eight chart requires2<=scalar_grade<=7 and at least4 ghosts of each dotted species.')
        spec = dict(spec)
        for field in ('pattern', 'indices', 'plus', 'minus'):
            spec[field] = tuple(spec[field])
        # The inherited lower-scalar constructor retains the same total
        # dotted weight and the same exact number of unmarked pm paths.
        super().__init__(power - scalar_grade + 2, spec)
        self.project = PfaffianCoefficient(scalar_grade, 0)
        self.letters += 3 * (scalar_grade - 2)
        self.pf_degree += 3 * (scalar_grade - 2)
        self.power = power
        self.scalar_grade = scalar_grade
        self.colours = power + 2 * scalar_grade + 1
        assert self.letters == 2 * power + scalar_grade
        assert self.pf_degree in (self.colours + 1, self.colours + 2)


def specifications():
    rows = core_specs()
    assert len(rows) == 56
    return rows
