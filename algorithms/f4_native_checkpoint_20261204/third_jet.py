"""Complete native source and classical-action coefficients for one third jet.

The input is an actual 14-slot trace recipe in the existing F4 convention.
All 4*52 independent third-jet coordinates and all 6*52 second-jet action
coordinates are retained.  This is an exact contraction algorithm, not a
complete invariant-basis or sampled-zero certificate.
"""
from itertools import combinations
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "f4_resume_20261204"))
from opened_gradient import FULL_MASK, PAIRS, OpenedGradient, literal_trace

TRIPLES = tuple(combinations(range(4), 3))


def third_last(traces):
    traces = tuple(tuple(tuple(token) for token in word) for word in traces)
    positions = [(t, i) for t, word in enumerate(traces)
                 for i, token in enumerate(word) if len(token) == 3]
    if len(positions) != 1 or any(len(token) != 1
            for t, word in enumerate(traces) for i, token in enumerate(word)
            if (t, i) != positions[0]):
        raise ValueError("one independent third jet and eleven first jets required")
    t, i = positions[0]
    word = traces[t]
    answer = (word[i + 1:] + word[:i + 1],) + traces[:t] + traces[t + 1:]
    literal_trace.validate_recipe(answer)
    return answer


class OpenedThirdJet(OpenedGradient):
    def evaluate(self, traces):
        if 676 * int(np.max(np.abs(self.generators))) * (self.prime - 1) >= 2**63:
            raise OverflowError("native-colour contraction exceeds the exact int64 bound")
        groups, global_phase = literal_trace.validate_recipe(third_last(traces))
        marked, spectators = groups[0], groups[1:]
        counts = tuple(sum(token.count(group) for token in marked)
                       for group in range(4))
        matrices = np.zeros((4, 26, 26), dtype=np.int64)
        divisions = ((FULL_MASK, 0, 1),) if not spectators else literal_trace.splits(FULL_MASK, counts)
        for marked_mask, rest_mask, split_phase in divisions:
            scalar = self.even_traces(spectators, rest_mask)
            if not scalar:
                continue
            for previous, phase, triple in literal_trace.extensions(marked[-1], marked_mask):
                index = TRIPLES.index(triple)
                factor = global_phase * split_phase * phase * scalar % self.prime
                matrices[index] = (matrices[index] + factor * self.word(marked[:-1], previous)) % self.prime
        source = np.einsum("aij,kji->ka", self.generators, matrices, optimize=False) % self.prime
        # tr([X,Y] M) = tr(Y [M,X]); every native colour stays present.
        action_matrices = np.zeros((6, 26, 26), dtype=np.int64)
        for k, (i, j, ell) in enumerate(TRIPLES):
            for first, pair, sign in ((i, (j, ell), 1), (j, (i, ell), -1), (ell, (i, j), 1)):
                index = PAIRS.index(pair)
                commutator = (matrices[k] @ self.first[first] - self.first[first] @ matrices[k]) % self.prime
                action_matrices[index] = (action_matrices[index] + sign * commutator) % self.prime
        action = np.einsum("aij,kji->ka", self.generators, action_matrices, optimize=False) % self.prime
        source_value = sum(int(source[k] @ self.coefficients[16 + k]) for k in range(4)) % self.prime
        action_value = sum(int(action[k] @ self.coefficients[4 + 2 * k]) for k in range(6)) % self.prime
        q0_squared = 0
        for k, (i, j) in enumerate(PAIRS):
            commutator = (self.first[i] @ self.first[j] - self.first[j] @ self.first[i]) % self.prime
            q0_squared = (q0_squared + int(np.sum(commutator * action_matrices[k].T))) % self.prime
        return {"third_jet_coordinates": source.astype(int).tolist(),
                "Q0_second_jet_coordinates": action.astype(int).tolist(),
                "source": int(source_value), "Q0": int(action_value), "Q0_squared": int(q0_squared),
                "source_coordinate_count": 208, "action_coordinate_count": 312,
                "word_cache": self.word.cache_info()._asdict(),
                "even_trace_cache": self.even_traces.cache_info()._asdict()}


def scalar_source_coordinate(seed, prime, traces, coordinate):
    reference = literal_trace.LiteralTrace(seed, prime, with_derivation=False)
    generators, _ = literal_trace.native_representation()
    for triple in TRIPLES:
        reference.jets[triple] = {}
    triple, colour = divmod(coordinate, 52)
    reference.jets[TRIPLES[triple]] = {3: generators[colour] % prime}
    value = reference.evaluate(traces).get(3, 0)
    reference.clear()
    return int(value)


def scalar_action_coordinate(seed, prime, traces, coordinate):
    """Independently expand the complete literal derivative before evaluation."""
    reference = literal_trace.LiteralTrace(seed, prime, with_derivation=False)
    generators, _ = literal_trace.native_representation()
    for pair in PAIRS:
        reference.jets[pair] = {}
    pair, colour = divmod(coordinate, 52)
    reference.jets[PAIRS[pair]] = {1: generators[colour] % prime}
    value = sum(coefficient * reference.evaluate(term).get(1, 0)
                for coefficient, term in literal_trace.derivative(traces)) % prime
    reference.clear()
    return int(value)
