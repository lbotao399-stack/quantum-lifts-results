"""Every native first-jet derivative of an actual fourteen-slot trace recipe.

The returned four-by-52 array differentiates the original scalar polynomial.
It has no rescaling by its degree and no assumed invariant-basis completeness.
"""
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "f4_resume_20261204"))
from opened_gradient import FULL_MASK, OpenedGradient, literal_trace


def first_only(traces):
    traces = tuple(tuple(tuple(token) for token in word) for word in traces)
    literal_trace.validate_recipe(traces)
    if any(len(token) != 1 for word in traces for token in word):
        raise ValueError("the terminal recipe requires fourteen even first jets")
    if any(not word for word in traces):
        raise ValueError("empty trace factors are outside the registered interface")
    return traces


class OpenedTerminal(OpenedGradient):
    def evaluate(self, traces):
        traces = first_only(traces)
        prime = self.prime
        if 676 * int(np.max(np.abs(self.generators))) * (prime - 1) >= 2**63:
            raise OverflowError("native-colour contraction exceeds the int64 bound")
        matrices = np.zeros((4, 26, 26), dtype=np.int64)
        openings = 0
        for t, original_word in enumerate(traces):
            for position in range(len(original_word)):
                # All coefficients are even. Rotation and moving this trace
                # factor introduce no physical exterior sign. validate_recipe
                # recomputes the original labelled-Taylor epsilon phase.
                rotated = original_word[position + 1:] + original_word[:position + 1]
                opened = (rotated,) + traces[:t] + traces[t + 1:]
                groups, global_phase = literal_trace.validate_recipe(opened)
                marked, spectators = groups[0], groups[1:]
                counts = tuple(sum(token.count(group) for token in marked)
                               for group in range(4))
                divisions = ((FULL_MASK, 0, 1),) if not spectators else literal_trace.splits(FULL_MASK, counts)
                for marked_mask, rest_mask, split_phase in divisions:
                    scalar = self.even_traces(spectators, rest_mask)
                    if not scalar:
                        continue
                    for previous, phase, labels in literal_trace.extensions(marked[-1], marked_mask):
                        if len(labels) != 1:
                            raise ValueError("opened terminal occurrence must be a first jet")
                        factor = global_phase * split_phase * phase * scalar % prime
                        matrices[labels[0]] = (matrices[labels[0]]
                            + factor * self.word(marked[:-1], previous)) % prime
                openings += 1
        if openings != 14:
            raise AssertionError("every original first-jet occurrence must be opened")
        coordinates = np.einsum("aij,kji->ka", self.generators, matrices, optimize=False) % prime
        groups, phase = literal_trace.validate_recipe(traces)
        source = int(phase * self.even_traces(groups, FULL_MASK) % prime)
        flavour_contractions = (coordinates @ self.coefficients[:4].T) % prime
        # Entry(j,i) is the derivative under X_j -> X_j + t X_i.
        weights = (4, 4, 4, 2)
        for j in range(4):
            if int(flavour_contractions[j, j]) != weights[j] * source % prime:
                raise ArithmeticError("native flavour homogeneity failed")
        annihilating_pairs = [(j, i) for j in range(4) for i in range(4)
                              if i != j and (j == 3 or i < 3)]
        if len(annihilating_pairs) != 9:
            raise AssertionError("the fixed highest-weight line has nine off-diagonal stabilizers")
        for j, i in annihilating_pairs:
            if int(flavour_contractions[j, i]):
                raise ArithmeticError("native highest-weight identity failed")
        euler = int(np.trace(flavour_contractions) % prime)
        if euler != 14 * source % prime:
            raise ArithmeticError("degree-fourteen Euler identity failed")
        gauge_checks = []
        for generator in self.generators:
            value = 0
            for i in range(4):
                tangent = (generator @ self.first[i] - self.first[i] @ generator) % prime
                value = (value + int(np.sum(tangent * matrices[i].T))) % prime
            gauge_checks.append(value)
        if any(gauge_checks):
            raise ArithmeticError("native gauge-tangent identity failed")
        return {"first_jet_coordinates": coordinates.astype(int).tolist(),
                "source": source, "Euler_contraction": euler, "native_degree": 14,
                "native_Taylor_weight": list(weights),
                "flavour_contractions": flavour_contractions.astype(int).tolist(),
                "gauge_tangent_checks": gauge_checks, "Q0": 0,
                "source_coordinate_count": 208, "opened_occurrences": openings,
                "word_cache": self.word.cache_info()._asdict(),
                "even_trace_cache": self.even_traces.cache_info()._asdict()}


def scalar_derivative_coordinate(seed, prime, traces, coordinate):
    """Original scalar evaluator with one square-zero first-order perturbation.

    Only a single bookkeeping parameter occurs. Its coefficient algebra is
    the ordinary dual-number algebra: no product of two nonzero parameters
    survives, and no odd jet or physical parity has been changed.
    """
    if not 0 <= coordinate < 208:
        raise ValueError("native first-jet coordinate outside 0..207")
    traces = first_only(traces)
    evaluator = literal_trace.LiteralTrace(seed, prime, with_derivation=False)
    generators, _ = literal_trace.native_representation()
    first, colour = divmod(coordinate, 52)
    evaluator.jets[(first,)][1] = generators[colour] % prime
    value = int(evaluator.evaluate(traces).get(1, 0))
    evaluator.clear()
    return value


def scalar_source(seed, prime, traces):
    evaluator = literal_trace.LiteralTrace(seed, prime, with_derivation=False)
    value = int(evaluator.evaluate(first_only(traces)).get(0, 0))
    evaluator.clear()
    return value
