"""Exact batched native one-second-jet evaluations in the pinned F4 convention.

Double arrays hold integers only. Every dot product has at most 26 terms,
each bounded by (p-1)^2; all additions and products are below 2**53.
Consequently binary64 BLAS performs exact integer arithmetic in this range.
The residues are reduced after each matrix product and each addition. This
is an exact finite-field implementation, not a floating-rank computation.
"""
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'f4_resume_20261204'))
from opened_gradient import OpenedGradient, literal_trace, marked_last, FULL_MASK, PAIRS


class BatchedGradient:
    def __init__(self, seeds, prime=1009, cache_size=8192):
        if prime not in (1009, 1013):
            raise ValueError('native controls support primes 1009 and 1013')
        if 26 * (prime - 1)**2 >= 2**53:
            raise ArithmeticError('exact binary64 dot-product bound exceeded')
        self.seeds, self.prime = tuple(seeds), prime
        originals = [OpenedGradient(seed, prime) for seed in seeds]
        self.generators = originals[0].generators
        self.first = np.asarray([x.first for x in originals], dtype=np.float64)
        self.coefficients = np.asarray([x.coefficients for x in originals], dtype=np.int64)
        self.identity = np.broadcast_to(np.eye(26), (len(seeds), 26, 26)).copy()
        self.shape = self.identity.shape
        # Literal matrix entries and every intermediate are integral residues.
        assert 676 * int(np.max(np.abs(self.generators))) * (prime - 1) < 2**53

        @lru_cache(maxsize=cache_size)
        def word(tokens, mask):
            if not tokens:
                if mask:
                    raise ValueError('unused Taylor slots')
                return self.identity
            value = np.zeros(self.shape, dtype=np.float64)
            for previous, phase, labels in literal_trace.extensions(tokens[-1], mask):
                if len(labels) != 1:
                    raise ValueError('only first jets belong to the opened prefix')
                product = np.matmul(word(tokens[:-1], previous), self.first[:, labels[0]])
                value += phase * np.remainder(product, prime)
                np.remainder(value, prime, out=value)
            return value

        @lru_cache(maxsize=cache_size)
        def even_traces(groups, mask):
            if not groups:
                return np.full(len(seeds), int(mask == 0), dtype=np.float64)
            if len(groups) == 1:
                return np.remainder(np.trace(word(groups[0], mask), axis1=1, axis2=2), prime)
            counts = tuple(sum(token.count(group) for token in groups[0]) for group in range(4))
            value = np.zeros(len(seeds), dtype=np.float64)
            for first_mask, rest_mask, phase in literal_trace.splits(mask, counts):
                left = np.remainder(np.trace(word(groups[0], first_mask), axis1=1, axis2=2), prime)
                right = even_traces(groups[1:], rest_mask)
                value += phase * left * right
                np.remainder(value, prime, out=value)
            return value
        self.word, self.even_traces = word, even_traces

    def evaluate(self, traces):
        prime = self.prime
        groups, global_phase = literal_trace.validate_recipe(marked_last(traces))
        marked, spectators = groups[0], groups[1:]
        counts = tuple(sum(token.count(group) for token in marked) for group in range(4))
        matrices = np.zeros((len(self.seeds), 6, 26, 26), dtype=np.float64)
        divisions = ((FULL_MASK, 0, 1),) if not spectators else literal_trace.splits(FULL_MASK, counts)
        for marked_mask, rest_mask, split_phase in divisions:
            scalar = self.even_traces(spectators, rest_mask)
            if not np.any(scalar):
                continue
            for previous, phase, pair in literal_trace.extensions(marked[-1], marked_mask):
                index = PAIRS.index(pair)
                factor = np.remainder(global_phase * split_phase * phase * scalar, prime)
                matrices[:, index] += factor[:, None, None] * self.word(marked[:-1], previous)
                np.remainder(matrices[:, index], prime, out=matrices[:, index])
        coordinates = np.remainder(np.einsum('aij,nkji->nka', self.generators, matrices, optimize=False), prime)
        if not np.array_equal(coordinates, np.rint(coordinates)):
            raise ArithmeticError('nonintegral exact arithmetic output')
        coordinates = coordinates.astype(np.uint16)
        action = np.zeros(len(self.seeds), dtype=np.float64)
        for k, (i, j) in enumerate(PAIRS):
            commutator = np.remainder(np.matmul(self.first[:, i], self.first[:, j])
                                     - np.matmul(self.first[:, j], self.first[:, i]), prime)
            action += np.sum(commutator * matrices[:, k].transpose(0, 2, 1), axis=(1, 2))
            np.remainder(action, prime, out=action)
        return coordinates, action.astype(np.uint16)

    def clear(self):
        self.word.cache_clear()
        self.even_traces.cache_clear()
