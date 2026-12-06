"""Select and evaluate modular minors without materializing large Python scalar lists."""
import numpy as np
from flint import nmod_mat


def modular_matrix(values, prime):
    if values.size < 65536:
        return nmod_mat(values.tolist(),prime)
    matrix = nmod_mat(*values.shape,prime)
    for i,row in enumerate(values):
        for j,value in enumerate(row.tolist()):
            matrix[i,j] = value
    return matrix


def pivots(values, prime):
    if not values.size:
        return []
    reduced,rank = modular_matrix(values,prime).rref()
    columns = []
    start = 0
    for i in range(rank):
        start = next(j for j in range(start, reduced.ncols()) if reduced[i,j])
        columns.append(start)
        start += 1
    return columns


def determinant(values, prime):
    if values.shape[0] != values.shape[1]:
        raise ValueError("A determinant requires a square matrix")
    return int(modular_matrix(values, prime).det()) if values.size else 1


def minor(values, prime):
    rows = pivots(values.T,prime)
    columns = pivots(values[rows],prime) if rows else []
    det = determinant(values[np.ix_(rows,columns)],prime)
    if not det:
        raise ArithmeticError("The selected square minor is singular")
    return rows,columns,det
