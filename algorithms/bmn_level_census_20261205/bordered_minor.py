"""Extend a nonsingular minor by reducing only the newly evaluated rows modulo its span."""
import numpy as np

from modular_minors import modular_matrix
from panel_minor import panel_minor


def _centered_product_251(left, right, subtract_from):
    """Use exact binary32 partial sums with representatives from -125 to 125."""
    rows, inner = left.shape
    cols = right.shape[1]
    result = np.empty((rows, cols), dtype=np.uint8)
    representatives = np.arange(251, dtype=np.float32)
    representatives[126:] -= 251
    # Limit the contiguous right-hand tile to 32 MiB for the census frames.
    col_step = max(1, min(2048, (32 * 1024**2) // max(4 * inner, 1)))
    for col in range(0, cols, col_step):
        js = slice(col, col + col_step)
        b = np.ascontiguousarray(representatives[right[:, js]])
        for row in range(0, rows, 256):
            ii = slice(row, row + 256)
            a = np.ascontiguousarray(representatives[left[ii]])
            acc = np.zeros((len(a), b.shape[1]), dtype=np.float64)
            for k in range(0, inner, 1024):
                # 1024 * 125**2 = 16000000 < 2**24, for every addition order.
                acc += a[:, k:k+1024] @ b[k:k+1024]
            integer = acc.astype(np.int64)
            if subtract_from is not None:
                integer = subtract_from[ii, js].astype(np.int64) - integer
            result[ii, js] = integer % 251
    return result


def product(left, right, prime, subtract_from=None):
    inner = left.shape[1]
    if inner != right.shape[0] or inner*(prime-1)**2 >= 2**53:
        raise ValueError("The modular dot products must fit exactly in binary64")
    if (prime == 251 and left.size and right.size >= 1024**2
            and all(np.issubdtype(a.dtype, np.integer) and a.min() >= 0 and a.max() < 251
                    for a in (left, right))):
        return _centered_product_251(left, right, subtract_from)
    result = np.empty((len(left), right.shape[1]), dtype=np.min_scalar_type(prime-1))
    if not result.size:
        return result
    right = np.ascontiguousarray(right, dtype=np.float64)
    for start in range(0, len(left), 128):
        block = slice(start, start+128)
        integer = (left[block].astype(np.float64) @ right).astype(np.int64)
        if subtract_from is not None:
            integer = subtract_from[block].astype(np.int64) - integer
        result[block] = integer % prime
    return result


class BorderedMinor:
    def __init__(self, width, prime):
        self.prime = prime
        self.width = width
        self.pivots = []
        self.free = list(range(width))
        self.change = np.empty((0, width), dtype=np.min_scalar_type(prime-1))
        self.determinant = 1

    def extend(self, rows):
        if (rows.ndim != 2 or rows.shape[1] != self.width or not np.issubdtype(rows.dtype, np.integer)
                or (rows.size and (rows.min() < 0 or rows.max() >= self.prime))):
            raise ValueError("Expected reduced native evaluation rows of the registered width")
        if not self.free or not len(rows):
            return []
        residual = rows[:, self.free]
        if self.pivots:
            residual = product(rows[:, self.pivots], self.change, self.prime, residual)
        selected, columns, determinant = panel_minor(residual, self.prime)
        if not columns:
            return []
        used = set(columns)
        remaining = [j for j in range(len(self.free)) if j not in used]
        reduced = residual[selected]
        if remaining:
            inverse = modular_matrix(reduced[:, columns], self.prime).inv()
            coefficients = product(np.array(inverse.tolist(), dtype=np.int64), reduced[:, remaining], self.prime)
            old = product(self.change[:, columns], coefficients, self.prime, self.change[:, remaining])
            self.change = np.vstack((old, coefficients))
        else:
            self.change = np.empty((len(self.pivots)+len(columns), 0), dtype=self.change.dtype)
        self.pivots.extend(self.free[j] for j in columns)
        self.free = [self.free[j] for j in remaining]
        self.determinant = self.determinant*determinant % self.prime
        return selected
