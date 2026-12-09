"""Registered exact-residual fallback on the unchanged complete eigensystem.

Every residual and orthogonality entry is computed as an integer. Their exact
Frobenius norms replace only conservative numerical error estimates. No matrix,
level, eigenvector, statistic, threshold or trial is changed.
"""
import copy
from fractions import Fraction
import math

from flint import fmpz_mat
import numpy as np


def integer_matrix(array):
    rows = [[float(value).as_integer_ratio() for value in row] for row in array]
    denominator = max(pair[1] for row in rows for pair in row)
    if denominator & (denominator - 1):
        raise ValueError("A stored floating entry is not dyadic")
    return fmpz_mat([[numerator * (denominator // divisor) for numerator, divisor in row]
                     for row in rows]), denominator


def squared_frobenius(matrix, denominator):
    return Fraction(sum(int(matrix[row, column]) ** 2
                        for row in range(matrix.nrows()) for column in range(matrix.ncols())),
                    denominator ** 2)


def sqrt_upper(value):
    if value < 0:
        raise ValueError("A squared norm cannot be negative")
    scaled = value.numerator << 240
    integer = math.isqrt(scaled // value.denominator)
    if integer * integer * value.denominator < scaled:
        integer += 1
    answer = Fraction(integer, 1 << 120)
    if answer * answer < value:
        raise ArithmeticError("Invalid rational square-root enclosure")
    return answer


def float_upper(value):
    answer = float(value)
    if Fraction.from_float(answer) < value:
        answer = math.nextafter(answer, math.inf)
    if not math.isfinite(answer) or Fraction.from_float(answer) < value:
        raise ArithmeticError("Invalid outward binary64 conversion")
    return answer


def certify(matrix, values, vectors, original):
    if matrix.shape != (128, 128) or vectors.shape != (128, 128) or values.shape != (128,):
        raise ValueError("The complete 128-state eigensystem is required")
    coefficients, coefficient_denominator = integer_matrix(matrix)
    vector_integers, vector_denominator = integer_matrix(vectors)
    diagonal, eigenvalue_denominator = integer_matrix(np.diag(values))
    denominator = max(coefficient_denominator, eigenvalue_denominator)
    residual = ((coefficients * vector_integers) * (denominator // coefficient_denominator)
                - (vector_integers * diagonal) * (denominator // eigenvalue_denominator))
    orthogonality = (vector_integers.transpose() * vector_integers
                     - fmpz_mat(np.eye(128, dtype=int).tolist()) * vector_denominator ** 2)
    residual_squared = squared_frobenius(residual, denominator * vector_denominator)
    orthogonality_squared = squared_frobenius(orthogonality, vector_denominator ** 2)
    residual_bound = sqrt_upper(residual_squared)
    defect_bound = sqrt_upper(orthogonality_squared)
    if defect_bound >= 1:
        raise ValueError("The complete eigenvector matrix could be singular")
    row_norm = Fraction.from_float(original["centred_matrix_row_norm_bound"])
    shift = original["centering_shift"]
    largest_centered_value = max(abs(Fraction.from_float(float(value)) - shift) for value in values)
    eigenvalue_error = float_upper(residual_bound + (row_norm + largest_centered_value) * defect_bound)
    if eigenvalue_error > original["eigenvalue_error_bound"]:
        raise ValueError("The exact fallback did not refine the original error bound")
    result = copy.deepcopy(original)
    result.update({
        "residual_norm_bound": float_upper(residual_bound),
        "orthogonality_norm_bound": float_upper(defect_bound),
        "eigenvalue_error_bound": eigenvalue_error,
        "lower": [math.nextafter(float(value) - eigenvalue_error, -math.inf) for value in values],
        "upper": [math.nextafter(float(value) + eigenvalue_error, math.inf) for value in values],
        "exact_frobenius": {
            "residual_squared": str(residual_squared),
            "orthogonality_squared": str(orthogonality_squared),
            "square_root_enclosure_denominator_power": 120,
            "residual_sqrt_upper_numerator": str(int(residual_bound * (1 << 120))),
            "orthogonality_sqrt_upper_numerator": str(int(defect_bound * (1 << 120))),
            "primary_eigenvalue_error_bound": original["eigenvalue_error_bound"],
            "primary_disjoint_intervals": original["disjoint_intervals"],
            "integer_entries_checked": 32768,
        },
    })
    result["disjoint_intervals"] = all(result["upper"][index] < result["lower"][index + 1]
                                        for index in range(127))
    return result
