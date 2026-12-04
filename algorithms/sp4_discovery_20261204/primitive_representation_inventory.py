#!/usr/bin/env python3
"""Exact Schur/character inventory for the complete Sp4 primitive audit.

No cohomology rank is inferred from an Euler characteristic.  Relation
multiplicities bound actual native maps constructed and checked separately.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import argparse
import json
import math
from pathlib import Path

import descendant_relations as dr
from sp_dimensions import invariant_trace, partitions, character


def transpose(shape):
    return tuple(sum(value >= index for value in shape) for index in range(1, shape[0] + 1)) if shape else ()


def contains(shape, inner):
    return len(inner) <= len(shape) and all(shape[i] >= inner[i] for i in range(len(inner)))


def horizontal_strip(shape, inner):
    return contains(shape, inner) and all((inner[i] if i < len(inner) else 0) >= (
        shape[i + 1] if i + 1 < len(shape) else 0) for i in range(len(shape)))


def vertical_strip(shape, inner):
    return horizontal_strip(transpose(shape), transpose(inner))


def covers(shape, inner):
    return sum(shape) == sum(inner) + 1 and contains(shape, inner)


@lru_cache(None)
def invariant_multiplicity(shape, rank):
    answer = Fraction(0)
    for cycles in partitions(sum(shape)):
        centralizer = math.prod(length ** multiplicity * math.factorial(multiplicity)
                               for length, multiplicity in Counter(cycles).items())
        answer += Fraction(invariant_trace(cycles, rank) * character(shape, cycles), centralizer)
    assert answer.denominator == 1 and answer >= 0
    return int(answer)


def linear_relation_multiplicity(coordinate_shape, rank=4):
    shape = transpose(coordinate_shape)
    stable_rank = (sum(shape) + 1) // 2
    return invariant_multiplicity(shape, stable_rank) - invariant_multiplicity(shape, rank)


def one_quadratic_relation_multiplicity(coordinate_shape, rank=4):
    degree = sum(coordinate_shape)
    answer = 0
    for linear_shape in partitions(degree - 2):
        if not horizontal_strip(coordinate_shape, linear_shape):
            continue
        slot_shape = transpose(linear_shape)
        for full_slot_shape in partitions(degree - 1):
            if covers(full_slot_shape, slot_shape):
                answer += invariant_multiplicity(full_slot_shape, (degree + 1) // 2) - invariant_multiplicity(full_slot_shape, rank)
    return answer


def inventory(output):
    no_relations = []
    for length in range(1, 10):
        for cycles in partitions(length):
            assert invariant_trace(cycles, 5) == invariant_trace(cycles, 4)
            no_relations.append(list(cycles))
    first = []
    for shape in partitions(10):
        multiplicity = invariant_multiplicity(shape, 5) - invariant_multiplicity(shape, 4)
        expected = int(all(value % 2 == 0 for value in shape))
        assert multiplicity == expected
        if multiplicity:
            first.append({'adjoint_slot_shape': list(shape), 'coordinate_shape': list(transpose(shape)),
                          'multiplicity': multiplicity, 'multilinear_dimension': character(shape, (1,) * 10)})
    assert sum(row['multilinear_dimension'] for row in first) == 945
    omega_shapes = [shape for shape in partitions(13) if vertical_strip(shape, (3, 3))]
    assert omega_shapes == [(4, 4, 1, 1, 1, 1, 1), (4, 3, 1, 1, 1, 1, 1, 1), (3, 3, 1, 1, 1, 1, 1, 1, 1)]
    wanted = (4, 4, 1, 1, 1, 1, 1)
    predecessor_shapes = [shape for shape in partitions(12) if covers(wanted, shape)]
    translation = []
    for shape in predecessor_shapes:
        translation.append({'coordinate_shape': list(shape),
                            'source_relation_multiplicity': one_quadratic_relation_multiplicity(shape),
                            'terminal_relation_multiplicity': linear_relation_multiplicity(shape),
                            'six_pair_trace_multiplicity': int(all(value % 2 == 0 for value in transpose(shape)))})
    assert {(tuple(row['coordinate_shape']), row['source_relation_multiplicity'],
             row['terminal_relation_multiplicity'], row['six_pair_trace_multiplicity']) for row in translation} == {
        ((4, 4, 1, 1, 1, 1), 12, 13, 1), ((4, 3, 1, 1, 1, 1, 1), 17, 9, 0)}
    factor_shapes = [shape for shape in partitions(11) if vertical_strip(wanted, shape)]
    old_omega_shapes = [shape for shape in partitions(11) if vertical_strip(shape, (3, 3))]
    assert factor_shapes == old_omega_shapes
    result = {'passed': True, 'group': 'Sp4',
              'no_finite_relations_lengths_one_through_nine': {'tested_cycle_types': no_relations},
              'complete_first_relation_module': first,
              'first_relation_multilinear_dimension': 945,
              'omega_complete_possible_GL_shapes': [list(shape) for shape in omega_shapes],
              'desired_parent_GL_shape': list(wanted),
              'all_supertranslation_predecessor_GL_shapes': translation,
              'length_nine_degree_eleven_product_factor_GL_shapes': [list(shape) for shape in factor_shapes],
              'equal_complete_old_omega_GL_support': True,
              'cohomology_decisions': 'None inferred from characters; exact native ranks and old complete Sp4 omega zero are separate inputs.',
              'source_sha256': dr.native.sha256(__file__)}
    dr.native.save_json(output, result)
    print(json.dumps(result, indent=2))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    inventory(args.output)
