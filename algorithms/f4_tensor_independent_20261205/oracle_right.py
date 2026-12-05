"""Literal integer full-gradient oracle; input tensors are reconstructed over Q."""
import ctypes
import random
import numpy as np
from check import rational_corners


class IntegerRightOracle:
    def __init__(self, library, prime):
        self.prime = prime
        native, lower, upper = rational_corners()
        self.corners = []
        for sparse in (lower, upper):
            full = np.zeros((26,) * 4, dtype=np.uint32)
            for indices, value in sparse.items():
                full[indices] = value.numerator * pow(value.denominator, -1, prime) % prime
            self.corners.append(full)
        self.generators = np.zeros((52, 26, 26), dtype=np.int64)
        for a, entries in enumerate(native['matrices']):
            for i, j, value in entries:
                self.generators[a, i, j] = int(value)
        self.lib = ctypes.CDLL(str(library.resolve()))
        self.lib.f4_integer_reverse_right.argtypes = [ctypes.c_uint32] + [ctypes.c_void_p] * 7
        self.lib.f4_integer_reverse_right.restype = ctypes.c_int
        self.lib.f4_integer_reverse_right_error.restype = ctypes.c_char_p

    def evaluate(self, seed, candidate, halves):
        p = self.prime
        rng = random.Random(seed)
        coefficients = np.asarray([[rng.randrange(-3, 4) for _ in range(52)] for _ in range(4)], dtype=np.int64)
        first = ((coefficients @ self.generators.reshape(52, 676)).reshape(4, 26, 26) % p).astype(np.uint32)
        patterns = []
        for side in ('left_half', 'right_half'):
            pattern = halves[candidate[side]]
            patterns.append(np.asarray(pattern['end'] + pattern['middle'], dtype=np.int32))
        join = np.asarray(candidate['join'], dtype=np.int32)
        out = np.zeros(1 + 16 * 676, dtype=np.uint32)
        status = self.lib.f4_integer_reverse_right(p, self.corners[0].ctypes.data, self.corners[1].ctypes.data,
                    first.ctypes.data, patterns[0].ctypes.data, patterns[1].ctypes.data, join.ctypes.data, out.ctypes.data)
        if status:
            raise ArithmeticError(self.lib.f4_integer_reverse_right_error().decode())
        matrix_gradients = out[1:1 + 4 * 676].reshape(4, 676).astype(np.int64)
        marked = out[1 + 4 * 676:1 + 10 * 676].reshape(6, 676).astype(np.int64)
        right_marked = out[1 + 10 * 676:].reshape(6, 676).astype(np.int64)
        gradients = matrix_gradients @ self.generators.reshape(52, 676).T % p
        preimage = marked @ self.generators.reshape(52, 676).T % p
        right = right_marked @ self.generators.reshape(52, 676).T % p
        return {'scalar': int(out[0]), 'gradient': gradients, 'middle_preimage': preimage, 'right_preimage': right, 'boundary': (right - preimage) % p}
