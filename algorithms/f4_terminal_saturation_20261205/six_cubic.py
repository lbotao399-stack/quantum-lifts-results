"""Six literal Albert vertices with a crossed two-cubic contraction in the join."""
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "f4_terminal_20261205"))
from native_albert import NativeAlbert, PAIRS, axis_apply, half_tape, reduce


def two_leg_action(tensor, matrix, legs, prime):
    moved = np.moveaxis(tensor, legs, (0, 1))
    joined = reduce(matrix @ moved.reshape(26 * 26, 26 * 26), prime)
    return np.moveaxis(joined.reshape(moved.shape), (0, 1), legs)


class CrossedEvaluation:
    def __init__(self, seeds, prime):
        self.prime = prime
        self.contexts = [NativeAlbert(seed, prime) for seed in seeds]
        native = self.contexts[0]
        # lower[u,k,v,l] already includes the full inverse form on the internal edge.
        tensor = native.lower.transpose(0, 2, 1, 3)
        for axis in (0, 1):
            tensor = axis_apply(tensor, native.inverse_metric, axis, prime)
        self.exchange = csr_matrix(tensor.reshape(676, 676))
        self.exchange_transpose = self.exchange.T.tocsr()

    def evaluate(self, candidate, halves):
        legs = tuple(combinations(range(4), 2))[candidate["id"] % 6]
        return [self.at_point(native, candidate, halves, legs) for native in self.contexts]

    def at_point(self, native, candidate, halves, legs):
        prime = self.prime
        left, li = half_tape(native.lower, native.first, native.commutators,
                             halves[candidate["left_half"]], prime, True)
        right, ri = half_tape(native.upper, native.first, native.commutators,
                              halves[candidate["right_half"]], prime, False)
        join = candidate["join"]
        left_value = left.values[li]
        aligned_right = right.values[ri].transpose(join)
        left_seed = two_leg_action(aligned_right, self.exchange, legs, prime)
        right_seed = two_leg_action(left_value, self.exchange_transpose, legs, prime)
        scalar = int(np.sum(left_value * left_seed)) % prime
        if int(np.sum(aligned_right * right_seed)) % prime != scalar:
            raise ArithmeticError("The two contractions of the six-cubic scalar differ")
        dl = left.backward(li, left_seed).transpose(0, 2, 1)
        dr = right.backward(ri, right_seed.transpose(np.argsort(join)))
        for derivative in (dl, dr):
            image = sum(int(np.sum(derivative[4+j] * bracket))
                        for j, bracket in enumerate(native.commutators)) % prime
            if image != scalar:
                raise ArithmeticError("Second-jet substitution failed")
        dx = reduce(dl[:4] + dr[:4], prime)
        for pair, (i, j) in enumerate(PAIRS):
            opened = reduce(dl[4+pair] + dr[4+pair], prime)
            dx[i] = reduce(dx[i] + opened @ native.first[j].T - native.first[j].T @ opened, prime)
            dx[j] = reduce(dx[j] + native.first[i].T @ opened - opened @ native.first[i].T, prime)
        generators = native.generators.reshape(52, 676).T
        gradient = reduce(dx.reshape(4, 676) @ generators, prime).astype(np.int64)
        flavour = gradient @ native.coefficients[:4].T % prime
        if not np.array_equal(flavour.diagonal(), np.array([4, 4, 4, 2]) * scalar % prime):
            raise ArithmeticError("Native four-flavour homogeneity failed")
        for j in range(4):
            for i in range(4):
                if i != j and (j == 3 or i < 3) and flavour[j, i]:
                    raise ArithmeticError("Highest-weight shear failed")
        return {"scalar": scalar, "gradient": gradient,
                "middle_preimage": reduce(dl[4:].reshape(6, 676) @ generators, prime),
                "right_preimage": reduce(dr[4:].reshape(6, 676) @ generators, prime)}
