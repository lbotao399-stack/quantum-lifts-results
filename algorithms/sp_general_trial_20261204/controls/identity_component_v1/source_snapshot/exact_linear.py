"""Exact finite-dimensional linear algebra with explicit primal and dual data.

Vectors are dictionaries from coordinate index to rational coefficient.
Every list of vectors represents the columns of a map.  This module has no
gauge-group, charge, candidate, archived-rank, or cohomology input.
"""
from __future__ import annotations

from fractions import Fraction

from flint import fmpq_mat


def clean(vector):
    return {key: Fraction(value) for key, value in vector.items() if value}


def add_scaled(target, source, scale):
    if not scale:
        return
    for key, value in source.items():
        updated = target.get(key, 0) + scale * value
        if updated:
            target[key] = updated
        else:
            target.pop(key, None)


def apply(columns, vector):
    result = {}
    for index, coefficient in vector.items():
        add_scaled(result, columns[index], coefficient)
    return result


def pairing(dual, vector):
    return sum((value * vector.get(index, 0) for index, value in dual.items()), Fraction())


def matrix(columns, nrows):
    result = fmpq_mat(nrows, len(columns))
    for j, vector in enumerate(columns):
        for i, value in vector.items():
            assert 0 <= i < nrows
            result[i, j] = str(value)
    return result


def entries(mat):
    return [{i: Fraction(str(mat[i, j])) for i in range(mat.nrows()) if mat[i, j]}
            for j in range(mat.ncols())]


def row_entries(mat, count=None):
    if count is None:
        count = mat.nrows()
    return [{j: Fraction(str(mat[i, j])) for j in range(mat.ncols()) if mat[i, j]}
            for i in range(count)]


class ExactSpan:
    """Sparse echelon reduction, retaining exact coordinates in input vectors."""

    def __init__(self):
        self.rows = {}
        self.coordinates = {}
        self.selected = []

    def reduce(self, vector):
        remainder, coordinates = clean(vector), {}
        for pivot in sorted(self.rows):
            coefficient = remainder.get(pivot, 0)
            if coefficient:
                add_scaled(remainder, self.rows[pivot], -coefficient)
                add_scaled(coordinates, self.coordinates[pivot], coefficient)
        return remainder, coordinates

    def append(self, vector, index):
        remainder, coordinates = self.reduce(vector)
        if not remainder:
            return False
        pivot = min(remainder)
        coefficient = remainder[pivot]
        self.rows[pivot] = {key: value / coefficient for key, value in remainder.items()}
        back = {index: Fraction(1)}
        add_scaled(back, coordinates, -1)
        self.coordinates[pivot] = {key: value / coefficient for key, value in back.items()}
        self.selected.append(index)
        return True

    def express(self, vector):
        remainder, coordinates = self.reduce(vector)
        if remainder:
            raise ValueError("Polynomial is outside the declared complete span")
        return coordinates


def kernel(columns, nrows):
    """Complete exact kernel, with an independent-coordinate identity minor."""
    ncols = len(columns)
    if not ncols:
        return [], {"rank": 0, "pivots": [], "free": []}
    if not nrows:
        return [{i: Fraction(1)} for i in range(ncols)], {
            "rank": 0, "pivots": [], "free": list(range(ncols))}
    reduced, rank = matrix(columns, nrows).rref()
    rows = row_entries(reduced, rank)
    pivots = [min(row) for row in rows]
    free = sorted(set(range(ncols)) - set(pivots))
    result = []
    for index in free:
        vector = {index: Fraction(1)}
        for pivot, row in zip(pivots, rows):
            if row.get(index, 0):
                vector[pivot] = -row[index]
        assert not apply(columns, vector)
        result.append(vector)
    assert len(result) + rank == ncols
    return result, {"rank": rank, "pivots": pivots, "free": free}


def boundary_reduction(incoming, dimension):
    if not incoming:
        return [], []
    reduced, rank = matrix(incoming, dimension).transpose().rref()
    rows = row_entries(reduced, rank)
    pivots = [min(row) for row in rows]
    assert len(pivots) == len(set(pivots))
    return rows, pivots


def reduce_boundaries(vector, rows, pivots):
    result = clean(vector)
    for row, pivot in zip(rows, pivots):
        add_scaled(result, row, -result.get(pivot, 0))
    return result


def cohomology(incoming, outgoing, dimension, target_dimension):
    """All cycles, boundaries, cohomology representatives and separating duals.

    No acyclicity or expected dimension is supplied.  Ranks are computed over
    Q; null vectors have a full identity minor; each reported dual is checked
    on every incoming column and every reported representative.
    """
    assert len(outgoing) == dimension
    assert all(not apply(outgoing, vector) for vector in incoming)
    cycles, out_info = kernel(outgoing, target_dimension)
    boundaries, boundary_pivots = boundary_reduction(incoming, dimension)
    expected = dimension - out_info["rank"] - len(boundaries)
    assert expected >= 0
    quotient_span, representatives, residuals = ExactSpan(), [], []
    for cycle in cycles:
        residual = reduce_boundaries(cycle, boundaries, boundary_pivots)
        if quotient_span.append(residual, len(residuals)):
            representatives.append(cycle)
            residuals.append(residual)
    assert len(representatives) == expected
    if not representatives:
        duals = []
    else:
        reduced, rank = matrix(residuals, dimension).transpose().rref()
        assert rank == expected
        dual_columns = [min(row) for row in row_entries(reduced, rank)]
        square = fmpq_mat([[str(vector.get(index, 0)) for index in dual_columns]
                          for vector in residuals])
        inverse = square.inv()
        coordinate_functionals = []
        for index in dual_columns:
            functional = {index: Fraction(1)}
            for row, pivot in zip(boundaries, boundary_pivots):
                if row.get(index, 0):
                    functional[pivot] = -row[index]
            coordinate_functionals.append(functional)
        duals = []
        for j in range(expected):
            dual = {}
            for k, functional in enumerate(coordinate_functionals):
                add_scaled(dual, functional, Fraction(str(inverse[k, j])))
            assert all(not pairing(dual, vector) for vector in incoming)
            assert [pairing(dual, vector) for vector in representatives] == [
                int(i == j) for i in range(expected)]
            duals.append(dual)
    return {"dimension": expected, "incoming_rank": len(boundaries),
            "outgoing_rank": out_info["rank"], "kernel": cycles,
            "kernel_certificate": out_info, "boundary_basis": boundaries,
            "boundary_pivots": boundary_pivots,
            "representatives": representatives, "duals": duals}


def quotient_by_formal(finite, formal, projection):
    """Complete H_finite / image(H_formal), retaining the complete image."""
    images = [apply(projection, vector) for vector in formal["representatives"]]
    image_classes = [{i: value for i, dual in enumerate(finite["duals"])
                      if (value := pairing(dual, vector))} for vector in images]
    quotient = cohomology(image_classes, [{} for _ in range(finite["dimension"])],
                          finite["dimension"], 0)
    representatives = [apply(finite["representatives"], vector)
                       for vector in quotient["representatives"]]
    duals = [apply(finite["duals"], vector) for vector in quotient["duals"]]
    for i, dual in enumerate(duals):
        assert all(not pairing(dual, vector) for vector in images)
        assert [pairing(dual, vector) for vector in representatives] == [
            int(i == j) for j in range(len(representatives))]
    return {"dimension": quotient["dimension"],
            "formal_image_dimension": quotient["incoming_rank"],
            "formal_image_vectors": images, "formal_image_classes": image_classes,
            "representatives": representatives, "duals": duals,
            "quotient_certificate": quotient}


def export_vectors(vectors):
    return [[[int(index), str(value)] for index, value in sorted(vector.items())]
            for vector in vectors]


def import_vectors(vectors):
    return [{int(index): Fraction(value) for index, value in vector} for vector in vectors]


def export_record(record):
    vector_fields = {"kernel", "boundary_basis", "representatives", "duals",
                     "formal_image_vectors", "formal_image_classes"}
    return {key: export_vectors(value) if key in vector_fields else
            export_record(value) if key == "quotient_certificate" else value
            for key, value in record.items()}
