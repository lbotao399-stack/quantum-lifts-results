"""Full native one-third-jet coefficients with the shared exact word cache."""
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'f4_complete_source_20261205'))
sys.path.insert(0, str(HERE.parent / 'f4_native_checkpoint_20261204'))
from native_batch import NativeBatch
from third_jet import third_last, TRIPLES, FULL_MASK, PAIRS, literal_trace


class ThirdBatch(NativeBatch):
    def evaluate(self, traces):
        prime = self.prime
        groups, global_phase = literal_trace.validate_recipe(third_last(traces))
        marked, spectators = groups[0], groups[1:]
        counts = tuple(sum(token.count(group) for token in marked) for group in range(4))
        matrices = np.zeros((len(self.seeds), 4, 26, 26), dtype=np.float64)
        divisions = ((FULL_MASK, 0, 1),) if not spectators else literal_trace.splits(FULL_MASK, counts)
        for marked_mask, rest_mask, split_phase in divisions:
            scalar = self.even_traces(spectators, rest_mask)
            if not np.any(scalar):
                continue
            for previous, phase, triple in literal_trace.extensions(marked[-1], marked_mask):
                index = TRIPLES.index(triple)
                factor = np.remainder(global_phase * split_phase * phase * scalar, prime)
                matrices[:, index] += factor[:, None, None] * self.word(marked[:-1], previous)
                np.remainder(matrices[:, index], prime, out=matrices[:, index])
        source = np.remainder(np.einsum('aij,nkji->nka', self.generators, matrices, optimize=False), prime)
        action_matrices = np.zeros((len(self.seeds), 6, 26, 26), dtype=np.float64)
        for index, (i, j, k) in enumerate(TRIPLES):
            for first, pair, sign in ((i, (j, k), 1), (j, (i, k), -1), (k, (i, j), 1)):
                target = PAIRS.index(pair)
                commutator = np.remainder(
                    np.matmul(matrices[:, index], self.first[:, first])
                    - np.matmul(self.first[:, first], matrices[:, index]), prime)
                action_matrices[:, target] += sign * commutator
                np.remainder(action_matrices[:, target], prime, out=action_matrices[:, target])
        action = np.remainder(np.einsum('aij,nkji->nka', self.generators, action_matrices, optimize=False), prime)
        square = np.zeros(len(self.seeds), dtype=np.float64)
        for index, (i, j) in enumerate(PAIRS):
            commutator = np.remainder(np.matmul(self.first[:, i], self.first[:, j])
                                      - np.matmul(self.first[:, j], self.first[:, i]), prime)
            square += np.sum(commutator * action_matrices[:, index].transpose(0, 2, 1), axis=(1, 2))
            np.remainder(square, prime, out=square)
        if not np.array_equal(source, np.rint(source)) or not np.array_equal(action, np.rint(action)):
            raise ArithmeticError('nonintegral bounded exact arithmetic')
        if np.any(square):
            raise ArithmeticError('native Q0 squared control failed')
        return source.astype(np.uint16), action.astype(np.uint16)


def exact_action_recipe(traces):
    """Unexpanded full polynomial action, with the original literal signs."""
    traces = tuple(tuple(tuple(token) for token in word) for word in traces)
    third_last(traces)
    terms = literal_trace.derivative(traces)
    if len(terms) != 6:
        raise ArithmeticError('the complete third-jet differential has six word terms')
    return [{'coefficient': int(coefficient), 'traces': term} for coefficient, term in terms]
