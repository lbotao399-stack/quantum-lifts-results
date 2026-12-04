"""Exact batched fourteen-occurrence differentiation in the native convention."""
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'f4_complete_source_20261205'))
from native_batch import NativeBatch
from batched_trace import literal_trace, FULL_MASK
sys.path.insert(0, str(HERE.parent / 'f4_native_checkpoint_20261204' / 'terminal'))
from opened_terminal import first_only


class BatchedTerminal(NativeBatch):
    def evaluate(self, traces):
        traces = first_only(traces)
        prime = self.prime
        matrices = np.zeros((len(self.seeds), 4, 26, 26), dtype=np.float64)
        openings = 0
        for t, original_word in enumerate(traces):
            for position in range(len(original_word)):
                rotated = original_word[position + 1:] + original_word[:position + 1]
                opened = (rotated,) + traces[:t] + traces[t + 1:]
                groups, global_phase = literal_trace.validate_recipe(opened)
                marked, spectators = groups[0], groups[1:]
                counts = tuple(sum(token.count(group) for token in marked) for group in range(4))
                divisions = ((FULL_MASK, 0, 1),) if not spectators else literal_trace.splits(FULL_MASK, counts)
                for marked_mask, rest_mask, split_phase in divisions:
                    scalar = self.even_traces(spectators, rest_mask)
                    if not np.any(scalar):
                        continue
                    for previous, phase, labels in literal_trace.extensions(marked[-1], marked_mask):
                        if len(labels) != 1:
                            raise ValueError('a terminal opening must retain one first jet')
                        factor = np.remainder(global_phase * split_phase * phase * scalar, prime)
                        matrices[:, labels[0]] += factor[:, None, None] * self.word(marked[:-1], previous)
                        np.remainder(matrices[:, labels[0]], prime, out=matrices[:, labels[0]])
                openings += 1
        if openings != 14:
            raise ArithmeticError('every labelled first-jet occurrence must be opened')
        coordinates = np.remainder(np.einsum('aij,nkji->nka', self.generators, matrices, optimize=False), prime)
        groups, phase = literal_trace.validate_recipe(traces)
        source = np.remainder(phase * self.even_traces(groups, FULL_MASK), prime)
        # These are exact identities at every retained full native assignment.
        # Coefficient magnitudes at most3 make each52-term contraction integral
        # below2**53. No derivative or physical trace normalization is changed.
        flavour = np.remainder(np.einsum('nja,nia->nji', coordinates, self.coefficients[:, :4], optimize=False), prime)
        for j, weight in enumerate((4, 4, 4, 2)):
            if np.any(flavour[:, j, j] != weight * source % prime):
                raise ArithmeticError('native flavour homogeneity failed')
        for j in range(4):
            for i in range(4):
                if i != j and (j == 3 or i < 3) and np.any(flavour[:, j, i]):
                    raise ArithmeticError('native highest-weight equation failed')
        if np.any(np.trace(flavour, axis1=1, axis2=2) % prime != 14 * source % prime):
            raise ArithmeticError('degree-fourteen Euler identity failed')
        if not np.array_equal(coordinates, np.rint(coordinates)):
            raise ArithmeticError('nonintegral output')
        return coordinates.astype(np.uint16), source.astype(np.uint16)
