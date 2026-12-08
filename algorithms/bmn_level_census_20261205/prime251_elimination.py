"""Exact prime-251 determinant and optional right solve using bounded binary32 dot products."""
import numpy as np
from flint import nmod_mat


def factor(matrix, rhs=None, block_size=128, tile_height=192, *, columns=None, transpose=False):
    prime = 251
    if matrix.ndim != 2 or not 1 <= block_size <= 256:
        raise ValueError("A square residue matrix and a block size in 1..256 are required")
    if tile_height < 1 or block_size*(prime-1)**2 >= 2**24:
        raise ValueError("An exact binary32 dot product is required")
    size = matrix.shape[0]
    if columns is None:
        if matrix.shape[1] != size:
            raise ValueError("A square residue matrix is required")
    else:
        columns = np.asarray(columns)
        if (columns.shape != (size,) or columns.size and (
                not np.issubdtype(columns.dtype,np.integer) or columns.min() < 0
                or columns.max() >= matrix.shape[1] or len(np.unique(columns)) != size)):
            raise ValueError("Invalid columns for the selected square minor")
        columns = columns.astype(np.intp, copy=False)
    arrays = [matrix] if rhs is None else [matrix, rhs]
    for a in arrays:
        if (a.ndim != 2 or a.shape[0] != size or not np.issubdtype(a.dtype,np.integer)
                or (a.size and (a.min() < 0 or a.max() >= prime))):
            raise ValueError("Every input must consist of reduced prime-251 residues")
    work = np.empty((size,size + (0 if rhs is None else rhs.shape[1])),dtype=np.uint8)
    if columns is None:
        work[:,:size] = matrix.T if transpose else matrix
    else:
        for first in range(0,size,tile_height):
            last = min(first+tile_height,size)
            if transpose:
                work[first:last,:size] = matrix[:,columns[first:last]].T
            else:
                work[first:last,:size] = np.take(matrix[first:last],columns,axis=1)
    if rhs is not None:
        work[:,size:] = rhs
    det = 1
    starts = range(0,size,block_size)
    for start in starts:
        stop = min(start+block_size,size)
        block = nmod_mat(work[start:stop,start:stop].tolist(),prime)
        pivot_det = int(block.det())
        if not pivot_det:
            # The panel transpose identifies a complete set of independent pivot rows.
            panel = nmod_mat(work[start:,start:stop].T.tolist(),prime)
            reduced, rank = panel.rref()
            if rank != stop-start:
                return 0, None
            col = 0
            for i in range(rank):
                while not reduced[i,col]:
                    col += 1
                if col != i:
                    work[[start+i,start+col],start:] = work[[start+col,start+i],start:]
                    det = -det
                col += 1
            block = nmod_mat(work[start:stop,start:stop].tolist(),prime)
            pivot_det = int(block.det())
            if not pivot_det:
                raise ArithmeticError("The replacement pivot block is singular")
        det = det*pivot_det % prime
        if stop == work.shape[1]:
            continue
        inverse = np.asarray(block.inv().tolist(),dtype=np.uint8).astype(np.float32)
        upper = (inverse @ work[start:stop,stop:].astype(np.float32)).astype(np.int32) % prime
        if rhs is not None:
            work[start:stop,stop:] = upper
        upper = upper.astype(np.float32)
        for left in range(stop,size,tile_height):
            right = min(left+tile_height,size)
            product = (work[left:right,start:stop].astype(np.float32) @ upper).astype(np.int32)
            work[left:right,stop:] = (work[left:right,stop:] - product) % prime
    if rhs is None:
        return det, None
    solution = work[:,size:].copy()
    for start in reversed(starts):
        stop = min(start+block_size,size)
        for left in range(stop,size,block_size):
            right = min(left+block_size,size)
            product = (work[start:stop,left:right].astype(np.float32)
                       @ solution[left:right].astype(np.float32)).astype(np.int32)
            solution[start:stop] = (solution[start:stop] - product) % prime
    return det, solution
