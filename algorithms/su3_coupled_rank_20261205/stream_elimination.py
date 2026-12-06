"""Discover a native echelon chart strip by strip, without a supplied rank or pivot list."""
from flint import nmod_mat
import numpy as np

from action import PRIME
from eliminate import directions


def product(left, right):
    from exact_blas_rows import matmul_mod
    return matmul_mod(left,right,PRIME)


def pivots_of(values):
    matrix = nmod_mat(values.tolist(),PRIME)
    echelon, rank = matrix.rref()
    return np.asarray(directions(echelon,rank),dtype=np.int64)


def square_inverse(values):
    matrix = nmod_mat(values.tolist(),PRIME)
    det = int(matrix.det())
    if not det:
        raise ArithmeticError("A selected Schur complement is singular")
    return np.asarray(matrix.inv().tolist(),dtype=np.int32), det


def factor_strip(values):
    """Choose the leftmost independent columns and independent original rows of a short strip."""
    height = len(values)
    active = np.flatnonzero(np.any(values,axis=0))
    pivots, selected = [], []
    remaining = np.arange(height)
    weights = None
    width = min(max(2*height,64),256)
    for start in range(0,len(active),width):
        cols = active[start:start+width]
        residual = values[np.ix_(remaining,cols)]
        if selected:
            residual = (residual - product(weights,values[np.ix_(selected,cols)])) % PRIME
        extra = pivots_of(residual)
        if not len(extra):
            continue
        found = pivots_of(residual[:,extra].T)
        selected.extend(remaining[found].tolist())
        pivots.extend(cols[extra].tolist())
        remaining = np.delete(remaining,found)
        inverse, determinant = square_inverse(values[np.ix_(selected,pivots)])
        if not len(remaining):
            break
        weights = product(values[np.ix_(remaining,pivots)],inverse).astype(np.int32)
    if not selected:
        return None
    normalized = np.empty((len(pivots),values.shape[1]),dtype=np.int32)
    for start in range(0,values.shape[1],2048):
        stop = min(values.shape[1],start+2048)
        normalized[:,start:stop] = product(inverse,values[selected,start:stop])
    return np.asarray(selected), np.asarray(pivots), normalized, determinant


def subtract(left, coefficients, rows):
    active = np.flatnonzero(np.any(coefficients,axis=0))
    if not len(active):
        return
    weights = np.ascontiguousarray(coefficients[:,active])
    for start in range(0,left.shape[1],2048):
        stop = min(left.shape[1],start+2048)
        right = rows[active,start:stop]
        left[:,start:stop] = (left[:,start:stop] - product(weights,right)) % PRIME


def permutation_sign(order):
    visited = np.zeros(len(order),dtype=bool)
    sign = 1
    for i in range(len(order)):
        if visited[i]:
            continue
        j = i
        while not visited[j]:
            visited[j] = True
            sign = -sign
            j = order[j]
        sign = -sign
    return sign


def discover(native, ids, rhs, previous, variables, batch):
    from native_stages import reduce_strip, substitutions
    columns, operations = substitutions(ids,previous,variables)
    original = np.searchsorted(columns,ids)
    blocks = []
    tests = []
    determinant = 1
    for start in range(0,len(rhs),batch):
        stop = min(len(rhs),start+batch)
        values = reduce_strip(native[start:stop],rhs[start:stop],original,len(columns),operations)
        for piv, rows in blocks:
            subtract(values,values[:,piv],rows)
        update = factor_strip(values)
        if update is None:
            continue
        chosen,piv,rows,minor = update
        if piv[-1] == len(columns)-1:
            raise ArithmeticError("The native affine system is inconsistent")
        for _,earlier in blocks:
            subtract(earlier,earlier[:,piv],rows)
        blocks.append((piv,rows))
        tests.extend((start+chosen).tolist())
        determinant = determinant*minor % PRIME
    checked = len(rhs)*len(columns)
    if not blocks:
        return np.empty((0,1),dtype=np.int32),columns[-1:],[],1,checked
    encountered = np.concatenate([p for p,_ in blocks])
    order = np.argsort(encountered)
    piv = encountered[order]
    if np.any(np.diff(piv) <= 0):
        raise ArithmeticError("A discovered pivot was used twice")
    keep = columns == variables
    for _,rows in blocks:
        keep |= np.any(rows,axis=0)
    chart = np.empty((len(piv),int(keep.sum())),dtype=np.int32)
    for local, rows in blocks:
        chart[np.searchsorted(piv,local)] = rows[:,keep]
    compressed = np.flatnonzero(keep)
    for j, row in zip(piv,chart,strict=True):
        first = np.flatnonzero(row)[0]
        if compressed[first] != j or row[first] != 1:
            raise ArithmeticError("The final chart is not in native echelon order")
    # Row and column permutations take the selected original minor from
    # discovery order to increasing evaluation and native coefficient order.
    row_order = np.argsort(tests)
    determinant = determinant*permutation_sign(order)*permutation_sign(row_order) % PRIME
    return chart,columns[keep],np.asarray(tests)[row_order].tolist(),determinant,checked
