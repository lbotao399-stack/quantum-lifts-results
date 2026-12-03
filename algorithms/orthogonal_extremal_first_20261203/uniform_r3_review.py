"""Exact polynomial-in-p review of the complete selected d1 coordinate.

This is a coefficient identity, not a finite-p fit.  The only exponent removed
is the common factor 2**(p-6)/(p-6)!.  Occupancy of all six exterior markers
forces the remaining factorial ratio to be either 1 or p-6.  The native
source and quantum normalizations are unchanged.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import factorial
from pathlib import Path
import argparse
import hashlib
import json

import verify


def normalized_source_polynomial(active, pairs):
    # The output is the exact polynomial in p-6 after both the original
    # source sign and the original S orientation are included.
    used_ghosts = sum(verify.PLUS in pair for pair in pairs)
    scalar_counts = tuple(1-pairs.count((i, i)) for i in verify.PHI)
    assert min(scalar_counts) >= 0
    result = Counter()
    occupancy_terms = 0
    for (mask, degree, used), value in verify.trace_polynomial(active).items():
        assert used in (0, 1)
        # n=(p-6)+4-used_ghosts spectators; n-occupied+used=p-6.
        occupied_required = 4-used_ghosts+used
        for choices in product((0, 1), repeat=3):
            if sum(choices) != occupied_required:
                continue
            other = 0
            ghost_value = Fraction(1)
            for take, bit, coefficient in zip(
                    choices, (9, 20, 34), (1, Fraction(1, 2), Fraction(1, 2))):
                if take:
                    ghost_value *= coefficient * verify.exterior_sign(other, bit)
                    other |= bit
            if mask & other or mask | other != 63:
                continue
            for scalar_degree, scalar_value in verify.scalar_spectators(scalar_counts).items():
                exponent = tuple(a+b for a, b in zip(degree, scalar_degree))
                scalar_value *= verify.determinant_functional(3, exponent)
                if not scalar_value:
                    continue
                denominator = 1
                for count in scalar_counts:
                    denominator *= factorial(count)
                # (p-6)!/(p-6-used)! * (-2)**(-used).
                # For used=1 this is -(p-6)/2, including the p=6 case.
                factor = Fraction(1) if used == 0 else Fraction(-1, 2)
                result[used] += (-value * ghost_value * scalar_value
                                 * verify.exterior_sign(mask, other) * factor / denominator)
                occupancy_terms += 1
    return {power: value for power, value in result.items() if value}, occupancy_terms


def run():
    local = {n: verify.local_coordinates(n) for n in (7, 11)}
    assert len(local[7]) == len(local[11]) == 19
    groups = {name: Counter() for name in ('three_scalars', 'three_scalars_two_ghosts', 'five_scalars')}
    rows = []
    for (active, pairs, at7), (active11, pairs11, at11) in zip(local[7], local[11]):
        assert (active, pairs) == (active11, pairs11)
        # The topology proof allows degree <=1 in N for one output trace,
        # degree 0 for two output traces; this is not an unbounded-degree fit.
        slope = (at11-at7)/4
        colour = {0: at7-7*slope, 1: slope}
        colour = {power: value for power, value in colour.items() if value}
        if len(pairs) == 2:
            assert not slope
        source, occupancy_terms = normalized_source_polynomial(active, pairs)
        terms = Counter()
        for p_power, source_value in source.items():
            for n_power, colour_value in colour.items():
                terms[p_power, n_power] += source_value*colour_value
        if len(active) == 3:
            group = 'three_scalars'
        elif any(letter >= 3 for letter in active):
            group = 'three_scalars_two_ghosts'
        else:
            group = 'five_scalars'
        groups[group].update(terms)
        rows.append(dict(active=active, pairs=pairs, marker_occupancy_terms=occupancy_terms,
                         source_after_common_factor={str(k): str(v) for k, v in source.items()},
                         quantum_colour_polynomial={str(k): str(v) for k, v in colour.items()},
                         contribution={f'{p},{n}': str(v) for (p, n), v in terms.items() if v}))
    groups = {key: {powers: value for powers, value in row.items() if value}
              for key, row in groups.items()}
    assert groups['three_scalars'] == {(0, 0): Fraction(-90), (0, 1): Fraction(45)}
    assert groups['three_scalars_two_ghosts'] == {(0, 0): Fraction(-270), (1, 0): Fraction(-135, 2)}
    assert groups['five_scalars'] == {(0, 0): Fraction(-270)}
    total = Counter()
    for row in groups.values():
        total.update(row)
    assert dict(total) == {(0, 0): Fraction(-630), (0, 1): Fraction(45), (1, 0): Fraction(-135, 2)}
    return dict(
        passed=True,
        domain='r=3, every integer p>=6; native orthogonal defining trace',
        common_factor='2^(p-6)/(p-6)!; an algebraic factor, not a source rescaling',
        polynomial_key='power of (p-6), power of N',
        finite_p_samples_used=0,
        complete_active_orientations=19,
        zero_quantum_orientations=sum(not row['quantum_colour_polynomial'] for row in rows),
        groups={key: {f'{p},{n}': str(value) for (p, n), value in row.items()}
                for key, row in groups.items()},
        total={f'{p},{n}': str(value) for (p, n), value in total.items()},
        expanded_formula='2^(p-6)/(p-6)! * (45*N - (135/2)*(p-6) - 630)',
        equivalent_original_formula='45*2^(p-7)/(p-6)! * (2*N-3*p-10)',
        rows=rows,
        coefficient_inputs_sha256=hashlib.sha256(Path(verify.__file__).read_bytes()).hexdigest(),
        review_code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        scope='Exact unbounded coefficient identity. Cohomological nonzero/zero statements additionally require the complete-target proof and the full SO14 image certificate.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    result = run()
    if args.out:
        args.out.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({key: value for key, value in result.items() if key != 'rows'}, indent=2))
