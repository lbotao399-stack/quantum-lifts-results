"""Exact full-column equations, complete homogeneous freedom and duals.

All nonzero coordinates of every supplied column are retained.  This module
does not select a representation, remove equations, or use a projector.
Its completeness claim concerns exactly the entire supplied column space;
the caller must certify that this is its complete mathematical source.
"""
from __future__ import annotations

from fractions import Fraction
import operator


class Unresolved(RuntimeError):
    """A resource guard is not a mathematical zero or inconsistency."""


def rational(value):
    if isinstance(value, Fraction):
        return value
    return Fraction(operator.index(value))


def clean(row):
    return {key: rational(value) for key, value in row.items() if rational(value)}


def pairing(functional, row):
    return sum((coefficient * row.get(key, 0)
                for key, coefficient in functional.items()), Fraction(0))


def combination(columns, coefficients):
    result = {}
    for index, factor in coefficients.items():
        for key, value in columns[index].items():
            changed = result.get(key, 0) + factor * value
            if changed:
                result[key] = changed
            else:
                result.pop(key, None)
    return result


class CompleteExactSpan:
    """Rational column elimination with an explicit complete nullspace.

    Each dependent column supplies a null vector with its new source index
    equal to one and no later source index.  Thus all stored null vectors
    are independent.  There is exactly one per non-pivot source column.
    Every pivot stores both its full image and its full source combination.
    """

    def __init__(self, *, coefficient_bit_limit=16384,
                 operation_limit=50000000, stored_entry_limit=10000000):
        self.coefficient_bit_limit = operator.index(coefficient_bit_limit)
        self.operation_limit = operator.index(operation_limit)
        self.stored_entry_limit = operator.index(stored_entry_limit)
        if min(self.coefficient_bit_limit, self.operation_limit,
               self.stored_entry_limit) < 1:
            raise ValueError("All resource guards must be positive integers.")
        self.columns = []
        self.pivots = {}
        self.homogeneous = []
        self.dependent_indices = []
        self.operations = 0
        self.maximum_coefficient_bits = 0
        self.stored_entries = 0

    def _charge(self, row):
        self.operations += len(row)
        if self.operations > self.operation_limit:
            raise Unresolved("The complete rational-operation guard was reached.")
        for value in row.values():
            value = rational(value)
            self.maximum_coefficient_bits = max(
                self.maximum_coefficient_bits, abs(value.numerator).bit_length(),
                value.denominator.bit_length())
        if self.maximum_coefficient_bits > self.coefficient_bit_limit:
            raise Unresolved("The exact coefficient-bit guard was reached.")

    def _store(self, *rows):
        self.stored_entries += sum(map(len, rows))
        if self.stored_entries > self.stored_entry_limit:
            raise Unresolved("The complete stored-entry guard was reached.")

    def _subtract(self, left, right, factor):
        self._charge(right)
        for key, value in right.items():
            changed = left.get(key, 0) - factor * value
            if changed:
                left[key] = changed
            else:
                left.pop(key, None)
        self._charge(left)

    def add(self, column):
        original = clean(column)
        self._charge(original)
        index = len(self.columns)
        self.columns.append(original)
        self._store(original)
        image, source = dict(original), {index: Fraction(1)}
        while image:
            key = min(image)
            if key not in self.pivots:
                scale = image[key]
                image = {coordinate: value / scale for coordinate, value in image.items()}
                source = {coordinate: value / scale for coordinate, value in source.items()}
                self._charge(image)
                self._charge(source)
                self._store(image, source)
                self.pivots[key] = image, source
                return
            previous_image, previous_source = self.pivots[key]
            factor = image[key]
            self._subtract(image, previous_image, factor)
            self._subtract(source, previous_source, factor)
        if source.get(index) != 1 or any(previous > index for previous in source):
            raise AssertionError("A complete homogeneous direction lost its triangular source index.")
        self._store(source)
        self.homogeneous.append(source)
        self.dependent_indices.append(index)

    def solve(self, target):
        target = clean(target)
        self._charge(target)
        residual, particular = dict(target), {}
        for key, (image, source) in sorted(self.pivots.items()):
            factor = residual.get(key, 0)
            if factor:
                self._subtract(residual, image, factor)
                self._subtract(particular, source, -factor)
        answer = {
            "source_columns": len(self.columns), "rank": len(self.pivots),
            "homogeneous_dimension": len(self.homogeneous),
            "homogeneous_coefficients": self.homogeneous,
            "homogeneous_distinguished_indices": self.dependent_indices,
            "full_coordinate_count": len(set(target).union(
                *(set(column) for column in self.columns))),
        }
        if residual:
            # Reverse the full triangular elimination on one nonzero residual
            # coordinate.  This gives a literal covector on the original maps.
            functional = {min(residual): Fraction(1)}
            for key, (image, _) in reversed(sorted(self.pivots.items())):
                value = pairing(functional, image)
                if value:
                    changed = functional.get(key, 0) - value
                    if changed:
                        functional[key] = changed
                    else:
                        functional.pop(key, None)
                    self._charge(functional)
            value = pairing(functional, target)
            if not value:
                raise AssertionError("The exact separating functional lost its nonzero pairing.")
            answer.update(status="inconsistent", separating_functional=functional,
                          separating_value=value, nonzero_full_residual=residual)
        else:
            answer.update(status="solved", particular_coefficients=particular)
        # These checks include every original image coordinate.  They do not
        # infer a zero from a sampled value, retained subset or modular rank.
        for direction in self.homogeneous:
            if combination(self.columns, direction):
                raise AssertionError("A homogeneous vector failed a full original equation.")
        if answer["source_columns"] != answer["rank"] + answer["homogeneous_dimension"]:
            raise AssertionError("Complete rank and nullity do not add to the full source dimension.")
        if answer["status"] == "solved":
            if combination(self.columns, particular) != target:
                raise AssertionError("The particular solution failed a full original equation.")
        elif any(pairing(functional, column) for column in self.columns):
            raise AssertionError("The separating functional does not annihilate every full column.")
        answer.update(
            full_original_equations_checked=True,
            complete_homogeneous_basis=True,
            elimination_operations=self.operations,
            maximum_coefficient_bits=self.maximum_coefficient_bits,
            stored_sparse_entries=self.stored_entries,
        )
        return answer


def solve(columns, target, **guards):
    span = CompleteExactSpan(**guards)
    for column in columns:
        span.add(column)
    return span.solve(target)
