"""Independent six-cubic replay with integer half tensors and explicit bracket variations."""
import ctypes
import gzip
from itertools import combinations
import json
from pathlib import Path
import random
import sys

import numpy as np
from flint import nmod_mat
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "f4_tensor_independent_20261205"))
from oracle_right import IntegerRightOracle

PAIRS = tuple(combinations(range(4), 2))
PRIME = 1009


def cubic_edges():
    native = json.loads(gzip.decompress((HERE.parent / "f4_resume_20261204/native26.json.gz").read_bytes()))
    metric = nmod_mat(26, 26, PRIME)
    for i, j, value in native["form"]:
        metric[i, j] = int(value) % PRIME
    inverse = metric.inv()
    inverse = np.array(inverse.tolist(), dtype=np.int64)
    cubic = np.zeros((26, 26, 26), dtype=np.int64)
    raw = (HERE.parent / "f4_native_checkpoint_20261204/albert_bank/cubic.json").read_bytes()
    for i, j, k, value in json.loads(raw)["cubic"]:
        cubic[k, i, j] = value
    arms = inverse @ cubic % PRIME
    # Sum the two independently raised legs attached to each original internal edge.
    exchange = np.zeros((676, 676), dtype=np.int64)
    for i, j in zip(*np.nonzero(inverse)):
        exchange += int(inverse[i, j]) * np.kron(arms[i], arms[j])
    return csr_matrix(exchange % PRIME)


class IntegerCrossing:
    def __init__(self, seeds, library):
        native = IntegerRightOracle(library, PRIME)
        self.corners, self.generators, self.lib = native.corners, native.generators, native.lib
        self.lib.half_value.argtypes = [ctypes.c_uint32] + [ctypes.c_void_p] * 5
        self.lib.half_pullback.argtypes = [ctypes.c_uint32] + [ctypes.c_void_p] * 6
        self.exchange = cubic_edges()
        self.points = []
        for seed in seeds:
            rng = random.Random(seed)
            coeff = np.asarray([[rng.randrange(-3, 4) for _ in range(52)] for _ in range(4)])
            first = (coeff @ self.generators.reshape(52, -1)).reshape(4, 26, 26) % PRIME
            brackets = np.stack([first[i] @ first[j] - first[j] @ first[i] for i, j in PAIRS]) % PRIME
            values = np.concatenate([first, brackets]).astype(np.uint32)
            variations = [(self.generators @ first[j] - first[j] @ self.generators,
                           first[i] @ self.generators - self.generators @ first[i]) for i, j in PAIRS]
            self.points.append((values, variations))

    def call(self, function, *arrays):
        if any(not a.flags.c_contiguous for a in arrays):
            raise ValueError("Noncontiguous integer input")
        if function(PRIME, *(a.ctypes.data for a in arrays)):
            raise ArithmeticError(self.lib.f4_integer_reverse_right_error().decode())

    def evaluate(self, candidate, halves):
        patterns = []
        for half in ("left_half", "right_half"):
            pattern = halves[candidate[half]]
            patterns.append(np.array(pattern["end"] + pattern["middle"], dtype=np.int32))
        pair = PAIRS[candidate["id"] % 6]
        order = pair + tuple(i for i in range(4) if i not in pair)
        orders = (order, tuple(candidate["join"][i] for i in order))
        return [self.at_point(values, variations, patterns, orders) for values, variations in self.points]

    def at_point(self, values, variations, patterns, orders):
        entries = [np.ascontiguousarray(values.transpose(0, 2, 1)), values]
        ends, matrices = [], []
        for side in range(2):
            end = np.empty((26,) * 4, dtype=np.uint32)
            value = np.empty_like(end)
            self.call(self.lib.half_value, self.corners[side], entries[side], patterns[side], end, value)
            ends.append(end)
            matrices.append(value.transpose(orders[side]).reshape(676, 676).astype(np.int64))
        left, right = matrices
        seeds = (self.exchange @ right % PRIME, self.exchange.T @ left % PRIME)
        scalar = int(np.sum(left * seeds[0])) % PRIME
        if scalar != int(np.sum(right * seeds[1])) % PRIME:
            raise ArithmeticError("Integer scalar contractions disagree")
        pullbacks = []
        for side in range(2):
            seed = seeds[side].reshape((26,) * 4).transpose(np.argsort(orders[side]))
            seed = np.ascontiguousarray(seed, dtype=np.uint32)
            derivative = np.empty((10, 26, 26), dtype=np.uint32)
            self.call(self.lib.half_pullback, self.corners[side], entries[side], patterns[side],
                      ends[side], seed, derivative)
            if side == 0:
                derivative = derivative.transpose(0, 2, 1)
            pullbacks.append(derivative.reshape(10, 676).astype(np.int64))
        literal = self.generators.reshape(52, 676)
        full = (pullbacks[0] + pullbacks[1]) % PRIME
        gradient = full[:4] @ literal.T
        for pair_index, (i, j) in enumerate(PAIRS):
            vi, vj = variations[pair_index]
            gradient[i] += vi.reshape(52, 676) @ full[4+pair_index]
            gradient[j] += vj.reshape(52, 676) @ full[4+pair_index]
        return {"scalar": scalar, "gradient": gradient % PRIME,
                "middle_preimage": pullbacks[0][4:] @ literal.T % PRIME,
                "right_preimage": pullbacks[1][4:] @ literal.T % PRIME}
