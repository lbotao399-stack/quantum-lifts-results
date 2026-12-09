"""Solve the complete raising kernel before the complete native Q0 equation.

This is block elimination of the same full joint system implemented by
full_native_primitive.py.  Every raw source and every raising equation is
retained.  The full raising kernel is a basis, not an idempotent operator.
No trace-count coordinates are discarded.  Every homogeneous direction is
pulled back to literal native trace polynomials.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
import math

from flint import fmpz_mat

import complete_exact_solve
import full_native_primitive


def combine(rows, coefficients):
    return complete_exact_solve.combination(rows, coefficients)


def complete_raising_kernel(words, weight, length, native, *,
                            maximum_raising_matrix_entries=10000000):
    blocks = defaultdict(list)
    for index, word in enumerate(words):
        blocks[native.shape(word)].append(index)
    basis, certificates = [], []
    for shape, indices in sorted(blocks.items()):
        columns = [{(direction, changed): coefficient
                    for direction in (1, 2, 3)
                    for changed, coefficient in native.raising(words[index], direction).items()}
                   for index in indices]
        coordinates = sorted({coordinate for column in columns for coordinate in column})
        if len(coordinates) * len(indices) > maximum_raising_matrix_entries:
            raise complete_exact_solve.Unresolved("A full raising block exceeded its dense-entry guard.")
        lookup = {coordinate: index for index, coordinate in enumerate(coordinates)}
        equations = fmpz_mat(len(coordinates), len(indices))
        for column_index, column in enumerate(columns):
            for coordinate, value in column.items():
                equations[lookup[coordinate], column_index] = value
        kernel, dimension = equations.nullspace()
        block_basis, block_recipes = [], []
        for column_index in range(dimension):
            recipe = {index: int(kernel[row_index, column_index])
                      for row_index, index in enumerate(indices) if kernel[row_index, column_index]}
            divisor = math.gcd(*recipe.values())
            if divisor == 0:
                raise AssertionError("A complete raising-kernel column is zero.")
            recipe = {index: Fraction(value, divisor) for index, value in recipe.items()}
            polynomial = {words[index]: value for index, value in recipe.items()}
            for direction in (1, 2, 3):
                raised = Counter()
                for word, coefficient in polynomial.items():
                    for changed, value in native.raising(word, direction).items():
                        raised[changed] += coefficient * value
                if any(raised.values()):
                    raise AssertionError("A complete raising-kernel vector failed a full literal equation.")
            block_basis.append(polynomial)
            block_recipes.append(recipe)
        if dimension:
            independence = fmpz_mat(len(indices), dimension,
                [int(kernel[row_index, column_index])
                 for row_index in range(len(indices)) for column_index in range(dimension)])
            if independence.rank() != dimension:
                raise AssertionError("The complete raising-kernel basis is dependent.")
        basis.extend(block_basis)
        certificates.append({"native_shape": shape, "source_indices": indices,
            "full_raising_coordinates": coordinates, "full_raising_rank": len(indices) - dimension,
            "complete_kernel_dimension": dimension, "kernel_source_recipes": block_recipes,
            "all_raising_equations_checked": True})
    dominant = weight[0] >= weight[1] and weight[2] >= weight[3] >= weight[4]
    expected = sum(native.dimensions(tuple(weight), length, max(3, length)).values()) if dominant else 0
    if len(basis) != expected:
        raise ArithmeticError({"reason": "Full raising kernel differs from the complete stable highest character",
                               "kernel_dimension": len(basis), "character_dimension": expected})
    return basis, certificates, expected


def solve(target, weight, length, *, native=None, maximum_source_words=100000,
          maximum_joint_entries=10000000, maximum_raising_matrix_entries=10000000,
          **guards):
    native = native or full_native_primitive.native_definitions()
    weight = tuple(weight)
    target = full_native_primitive.validate_target(target, weight, length, native)
    words, contents = full_native_primitive.source_basis(
        weight, length, native, maximum_source_words=maximum_source_words)
    highest, raising_certificates, expected = complete_raising_kernel(
        words, weight, length, native,
        maximum_raising_matrix_entries=maximum_raising_matrix_entries)
    columns = [native.q(polynomial) for polynomial in highest]
    if sum(map(len, columns)) > maximum_joint_entries:
        raise complete_exact_solve.Unresolved("The full differential on the complete raising kernel exceeded its entry guard.")
    exact = complete_exact_solve.solve(columns, target, **guards)
    if exact["status"] == "inconsistent":
        # A full literal dual on the unreduced joint equation is supplied by
        # the complete reference.  No partial coordinate dual is substituted.
        answer = full_native_primitive.solve(
            target, weight, length, native=native,
            maximum_source_words=maximum_source_words,
            maximum_joint_entries=maximum_joint_entries, **guards)
        if answer["status"] != "inconsistent":
            raise AssertionError("The complete factored and literal joint equations disagree.")
        answer["inconsistent_full_joint_fallback"] = True
    else:
        lookup = {word: index for index, word in enumerate(words)}
        homogeneous = [combine(highest, direction)
                       for direction in exact["homogeneous_coefficients"]]
        particular = combine(highest, exact["particular_coefficients"])
        if native.q(particular) != target:
            raise AssertionError("The factored particular primitive failed the full literal differential.")
        for polynomial in [particular] + homogeneous:
            for direction in (1, 2, 3):
                raised = Counter()
                for word, coefficient in polynomial.items():
                    for changed, value in native.raising(word, direction).items():
                        raised[changed] += coefficient * value
                if any(raised.values()):
                    raise AssertionError("The factored primitive or homogeneous vector fails a raising equation.")
        if any(native.q(polynomial) for polynomial in homogeneous):
            raise AssertionError("A pulled-back homogeneous direction fails the full differential.")
        answer = {"status": "solved", "source_columns": len(words),
            "rank": len(words) - expected + exact["rank"],
            "homogeneous_dimension": exact["homogeneous_dimension"],
            "homogeneous_coefficients": [{lookup[word]: value for word, value in polynomial.items()}
                                          for polynomial in homogeneous],
            "particular_coefficients": {lookup[word]: value for word, value in particular.items()},
            "homogeneous_native_polynomials": homogeneous,
            "particular_native_polynomial": particular,
            "full_original_equations_checked": True,
            "complete_homogeneous_basis": True,
            "inconsistent_full_joint_fallback": False}
    if answer["rank"] + answer["homogeneous_dimension"] != len(words):
        raise AssertionError("Full joint rank and nullity do not cover the complete raw source.")
    answer.update(schema="complete-factored-formal-native-highest-primitive-v1",
        weight=weight, source_length=length, source_words=words,
        complete_content_characters=contents, complete_raising_kernel=highest,
        raising_block_certificates=raising_certificates,
        complete_highest_character_dimension=expected,
        full_raising_rank=len(words) - expected,
        exact_Q0_equation_on_complete_raising_kernel=exact,
        literal_target=target,
        finite_colour_quotient_claim=False, quantum_lift_claim=False,
        new_discovery_claim=False, score_claim=0)
    return answer
