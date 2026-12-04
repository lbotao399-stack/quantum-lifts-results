"""Exterior outer-product contraction when two odd jets lie in distinct traces."""
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from opened_hessian import FULL_MASK, PAIRS, OpenedGradient, literal_trace, occurrences


class SplitTraceHessian(OpenedGradient):
    def __init__(self, seed, prime):
        super().__init__(seed, prime)

        @lru_cache(maxsize=4096)
        def partial(word, mask):
            matrices = np.zeros((6, 26, 26), dtype=np.int64)
            for previous, phase, pair in literal_trace.extensions(word[-1], mask):
                index = PAIRS.index(pair)
                matrices[index] = (matrices[index] + phase * self.word(word[:-1], previous)) % prime
            return (np.einsum("aij,kji->ka", self.generators, matrices, optimize=False) % prime).reshape(312)

        self.partial = partial

    def evaluate(self, traces):
        if 676 * int(np.max(np.abs(self.generators))) * (self.prime - 1) >= 2**63:
            raise OverflowError("native-colour contraction exceeds the exact int64 bound")
        traces, marked = occurrences(traces)
        if marked[0][0] == marked[1][0]:
            raise ValueError("the two odd second jets must lie in distinct trace factors")
        rotated = tuple(traces[t][i + 1:] + traces[t][:i + 1] for t, i in marked)
        rotated += tuple(word for t, word in enumerate(traces) if t not in (marked[0][0], marked[1][0]))
        groups, global_phase = literal_trace.validate_recipe(rotated)
        counts = tuple(sum(token.count(group) for token in groups[0]) for group in range(4))
        second_counts = tuple(sum(token.count(group) for token in groups[1]) for group in range(4))
        matrix = np.zeros((312, 312), dtype=np.int64)
        divisions = literal_trace.splits(FULL_MASK, counts)
        complete_divisions = 0
        for left_mask, right_mask, phase in divisions:
            left = self.partial(groups[0], left_mask)
            if len(groups) == 2:
                second_divisions = ((right_mask, 0, 1),)
            else:
                second_divisions = literal_trace.splits(right_mask, second_counts)
            for second_mask, spectator_mask, second_phase in second_divisions:
                complete_divisions += 1
                scalar = self.even_traces(groups[2:], spectator_mask)
                if not scalar:
                    continue
                right = self.partial(groups[1], second_mask)
                outer = np.outer(left, right)
                matrix = (matrix + global_phase * phase * second_phase * scalar * (outer - outer.T)) % self.prime
        return matrix, {"Taylor_divisions": complete_divisions,
                        "partial_native_gradient_cache": self.partial.cache_info()._asdict(),
                        "word_cache": self.word.cache_info()._asdict()}

    def clear(self):
        self.partial.cache_clear()
        super().clear()
