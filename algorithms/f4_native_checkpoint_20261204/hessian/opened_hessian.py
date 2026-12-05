"""Every native exterior Hessian entry of a literal two-second-jet trace.

Rows fix one native odd input as epsilon1; columns extract every epsilon2
input. Only word caches independent of that fixed odd input survive a row
change. All 312 native rows and columns are retained.
"""
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "f4_resume_20261204"))
from opened_gradient import FULL_MASK, PAIRS, OpenedGradient, literal_trace


def occurrences(traces):
    traces = tuple(tuple(tuple(token) for token in word) for word in traces)
    marked = [(t, i) for t, word in enumerate(traces)
              for i, token in enumerate(word) if len(token) == 2]
    if len(marked) != 2 or any(len(token) not in (1, 2) for word in traces for token in word):
        raise ValueError("two independent odd second jets and ten first jets required")
    literal_trace.validate_recipe(traces)
    return traces, marked


class OpenedHessian(OpenedGradient):
    def __init__(self, seed, prime):
        super().__init__(seed, prime)
        self.fixed_pair = None
        self.fixed_matrix = None

        @lru_cache(maxsize=16384)
        def mixed_word(tokens, mask):
            if all(len(token) == 1 for token in tokens):
                return self.word(tokens, mask)
            value = np.zeros((26, 26), dtype=np.int64)
            for previous, phase, labels in literal_trace.extensions(tokens[-1], mask):
                if len(labels) == 1:
                    factor = self.first[labels[0]]
                elif labels == self.fixed_pair:
                    factor = self.fixed_matrix
                else:
                    continue
                value = (value + phase * (mixed_word(tokens[:-1], previous) @ factor % prime)) % prime
            return value

        @lru_cache(maxsize=16384)
        def mixed_traces(groups, mask):
            if all(len(token) == 1 for word in groups for token in word):
                return self.even_traces(groups, mask)
            if len(groups) == 1:
                return int(np.trace(mixed_word(groups[0], mask)) % prime)
            counts = tuple(sum(token.count(group) for token in groups[0]) for group in range(4))
            value = 0
            for first_mask, rest_mask, phase in literal_trace.splits(mask, counts):
                value = (value + phase * int(np.trace(mixed_word(groups[0], first_mask)))
                         * mixed_traces(groups[1:], rest_mask)) % prime
            return value

        self.mixed_word, self.mixed_traces = mixed_word, mixed_traces

    def row(self, traces, coordinate):
        traces, marked = occurrences(traces)
        pair, colour = divmod(coordinate, 52)
        if not 0 <= coordinate < 312:
            raise ValueError("native odd coordinate out of range")
        self.fixed_pair, self.fixed_matrix = PAIRS[pair], self.generators[colour] % self.prime
        self.mixed_word.cache_clear()
        self.mixed_traces.cache_clear()
        matrices = np.zeros((6, 26, 26), dtype=np.int64)
        for number, (t, i) in enumerate(marked):
            word = traces[t]
            rotated = (word[i + 1:] + word[:i + 1],) + traces[:t] + traces[t + 1:]
            groups, global_phase = literal_trace.validate_recipe(rotated)
            opening, spectators = groups[0], groups[1:]
            # In the original ordered product, epsilon2 at the first odd
            # occurrence contributes -epsilon1*epsilon2; the second gives +.
            exterior_sign = -1 if number == 0 else 1
            counts = tuple(sum(token.count(group) for token in opening) for group in range(4))
            divisions = ((FULL_MASK, 0, 1),) if not spectators else literal_trace.splits(FULL_MASK, counts)
            for opening_mask, rest_mask, split_phase in divisions:
                scalar = self.mixed_traces(spectators, rest_mask)
                if not scalar:
                    continue
                for previous, phase, pair_labels in literal_trace.extensions(opening[-1], opening_mask):
                    index = PAIRS.index(pair_labels)
                    factor = exterior_sign * global_phase * split_phase * phase * scalar % self.prime
                    matrices[index] = (matrices[index] + factor * self.mixed_word(opening[:-1], previous)) % self.prime
        if 676 * int(np.max(np.abs(self.generators))) * (self.prime - 1) >= 2**63:
            raise OverflowError("native-colour contraction exceeds the exact int64 bound")
        return (np.einsum("aij,kji->ka", self.generators, matrices, optimize=False) % self.prime).reshape(312)

    def clear(self):
        self.mixed_word.cache_clear()
        self.mixed_traces.cache_clear()
        super().clear()


def scalar_coordinate(seed, prime, traces, first, second):
    """Original scalar oracle, with two individual native odd coordinates."""
    evaluator = literal_trace.LiteralTrace(seed, prime, with_derivation=False)
    generators, _ = literal_trace.native_representation()
    for pair in PAIRS:
        evaluator.jets[pair] = {}
    first_pair, first_colour = divmod(first, 52)
    second_pair, second_colour = divmod(second, 52)
    evaluator.jets[PAIRS[first_pair]][1] = generators[first_colour] % prime
    evaluator.jets[PAIRS[second_pair]][2] = generators[second_colour] % prime
    value = evaluator.evaluate(traces).get(3, 0)
    evaluator.clear()
    return int(value)


def scalar_action_coordinate(seed, prime, traces, coordinate):
    evaluator = literal_trace.LiteralTrace(seed, prime, with_derivation=False)
    generators, _ = literal_trace.native_representation()
    for pair in PAIRS:
        evaluator.jets[pair] = {}
    pair, colour = divmod(coordinate, 52)
    evaluator.jets[PAIRS[pair]] = {1: generators[colour] % prime}
    value = sum(coefficient * evaluator.evaluate(term).get(1, 0)
                for coefficient, term in literal_trace.derivative(traces)) % prime
    evaluator.clear()
    return int(value)


def action_coordinates(seed, prime, traces):
    """Exact graded derivative, retaining every literal one-second-jet term."""
    evaluator = OpenedGradient(seed, prime)
    value = np.zeros((6, 52), dtype=np.int64)
    for coefficient, target in literal_trace.derivative(traces):
        coordinates = evaluator.evaluate(target)["coordinates"]
        value = (value + coefficient * np.asarray(coordinates, dtype=np.int64)) % prime
    evaluator.clear()
    return value.reshape(312)


class OpenedHessianBatch(OpenedGradient):
    """Open all 52 native colours of a fixed Taylor pair in one batch."""
    def __init__(self, seed, prime):
        super().__init__(seed, prime)
        self.fixed_pair = None
        self.full_native = self.generators % prime

        @lru_cache(maxsize=512)
        def mixed_word(tokens, mask):
            if all(len(token) == 1 for token in tokens):
                return self.word(tokens, mask)
            value = np.zeros((52, 26, 26), dtype=np.int64)
            for previous, phase, labels in literal_trace.extensions(tokens[-1], mask):
                if len(labels) == 1:
                    factor = self.first[labels[0]]
                elif labels == self.fixed_pair:
                    factor = self.full_native
                else:
                    continue
                value = (value + phase * (mixed_word(tokens[:-1], previous) @ factor % prime)) % prime
            return value

        @lru_cache(maxsize=4096)
        def mixed_traces(groups, mask):
            if all(len(token) == 1 for word in groups for token in word):
                return self.even_traces(groups, mask)
            if len(groups) == 1:
                return np.trace(mixed_word(groups[0], mask), axis1=-2, axis2=-1) % prime
            counts = tuple(sum(token.count(group) for token in groups[0]) for group in range(4))
            value = np.zeros(52, dtype=np.int64)
            for first_mask, rest_mask, phase in literal_trace.splits(mask, counts):
                value = (value + phase * np.trace(mixed_word(groups[0], first_mask), axis1=-2, axis2=-1)
                         * mixed_traces(groups[1:], rest_mask)) % prime
            return value

        self.mixed_word, self.mixed_traces = mixed_word, mixed_traces

    def rows(self, traces, fixed_pair):
        traces, marked = occurrences(traces)
        if not 0 <= fixed_pair < 6:
            raise ValueError("native odd pair out of range")
        self.fixed_pair = PAIRS[fixed_pair]
        self.mixed_word.cache_clear()
        self.mixed_traces.cache_clear()
        matrices = np.zeros((52, 6, 26, 26), dtype=np.int64)
        for number, (t, i) in enumerate(marked):
            word = traces[t]
            rotated = (word[i + 1:] + word[:i + 1],) + traces[:t] + traces[t + 1:]
            groups, global_phase = literal_trace.validate_recipe(rotated)
            opening, spectators = groups[0], groups[1:]
            exterior_sign = -1 if number == 0 else 1
            counts = tuple(sum(token.count(group) for token in opening) for group in range(4))
            divisions = ((FULL_MASK, 0, 1),) if not spectators else literal_trace.splits(FULL_MASK, counts)
            for opening_mask, rest_mask, split_phase in divisions:
                scalar = self.mixed_traces(spectators, rest_mask)
                if not np.any(scalar):
                    continue
                for previous, phase, pair_labels in literal_trace.extensions(opening[-1], opening_mask):
                    index = PAIRS.index(pair_labels)
                    factor = exterior_sign * global_phase * split_phase * phase * scalar % self.prime
                    word_value = self.mixed_word(opening[:-1], previous)
                    if np.ndim(factor):
                        factor = factor[:, None, None]
                    matrices[:, index] = (matrices[:, index] + factor * word_value) % self.prime
        if 676 * int(np.max(np.abs(self.generators))) * (self.prime - 1) >= 2**63:
            raise OverflowError("native-colour contraction exceeds the exact int64 bound")
        return (np.einsum("aij,bkji->bka", self.generators, matrices, optimize=False) % self.prime).reshape(52, 312)

    def clear(self):
        self.mixed_word.cache_clear()
        self.mixed_traces.cache_clear()
        super().clear()
