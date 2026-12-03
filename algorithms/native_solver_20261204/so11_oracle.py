"""Terminating exact native coefficient oracle for every cochain in the chain.

The certificate can use lazy polynomials because the proof checks complete
homotopy and quotient identities. This module makes those recipes executable:
it answers any requested native coefficient without an archived cochain.
The general correction oracle is deliberately exhaustive; the solver uses
certified transposes and complete quotient restrictions for contractions.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache


class NativeChain:
    def __init__(self, packet, relation_case):
        from orthogonal_glueball_adjoint_replay import source_relation
        from orthogonal_glueball_second_sources import Relation
        self.source = source_relation()
        self.natural = packet['source_definition']['type'] == 'tensor_natural_Pfaffian_primitive'
        self.coefficients = {int(i): Fraction(c) for i, c in
                             packet['first_correction']['correction_coefficients'].items()}
        self.relations = {}
        for i in self.coefficients:
            spec = dict(relation_case['rows'][i]['spec'])
            spec['pattern'] = tuple(spec['pattern'])
            self.relations[i] = Relation(6, spec)

    @lru_cache(16384)
    def first_jet_input(self, stage, word):
        """The first-jet polynomial to which the stage's homotopy is applied."""
        from orthogonal_glueball_third_pair import encode
        if stage == 0:
            return self.source.coefficient(encode(word))
        if stage == 1:
            return (sum(c * self.relations[i].coefficient(encode(word))
                        for i, c in self.coefficients.items()) - self.quantum_coefficient(0, word))
        if stage in (2, 3):
            return -self.quantum_coefficient(stage - 1, word)
        raise ValueError('The complete chain has stages 0, 1, 2 and 3')

    @lru_cache(16384)
    def quantum_coefficient(self, stage, word):
        """All inverse native Q1 columns; omitted columns have zero incidence."""
        import mixed_incoming as traces
        from orthogonal_glueball_adjoint_replay import parents
        from rank_four_lowered_replay import Q1d_multi
        result = Fraction()
        for parent in parents([word], active_even=False):
            incidence = Fraction()
            for raw, c in Q1d_multi(parent, 11, 'SO_odd').items():
                sign, target = traces.so_canon(raw)
                if target == word:
                    incidence += sign * c
            if incidence:
                result += incidence * self.coefficient(stage, parent)
        return result

    @lru_cache(16384)
    def coefficient(self, stage, parent):
        """Return the exact coefficient of a canonical native cochain word."""
        from so11_algebra import natural_leading_terms
        if stage == 0 and self.natural:
            return sum(c * self.first_jet_input(0, word)
                       for word, c in natural_leading_terms(parent).items())
        from orthogonal_glueball_second_pair import tree_split
        from orthogonal_odd_trace_primitive import primitive
        result = Fraction()
        for word in self.inverse_tree_candidates(parent):
            if stage == 0:
                if not any(len(trace) % 2 for trace in word):
                    continue
                homotopy = primitive(word)
            else:
                homotopy, _ = tree_split(word)
            incidence = homotopy.get(parent, 0)
            if incidence:
                result += incidence * self.first_jet_input(stage, word)
        return result

    @staticmethod
    @lru_cache(8192)
    def inverse_tree_candidates(parent):
        """A complete finite superset of inverse sorting/reversal merges.

        The homotopy changes exactly one trace by merging two first jets.
        It never changes its multiset of first-jet constituents or another
        trace. Enumerating all cyclic/reversal orientations of that multiset
        therefore includes every possible preimage. Direct forward checking
        determines the exact incidence and discards the excess candidates.
        """
        import mixed_incoming as traces
        from fortuity.full.letters import Q_letter
        from orthogonal_glueball_first_pair import orientations
        locations = [(i, j) for i, trace in enumerate(parent) for j, (a, b, theta) in enumerate(trace)
                     if a + b + len(theta) == 2]
        if len(locations) != 1 or any(a + b + len(theta) > 2 for trace in parent for a, b, theta in trace):
            return ()
        trace_index, slot = locations[0]
        trace = parent[trace_index]
        letters = trace[:slot] + trace[slot + 1:]
        spectators = parent[:trace_index] + parent[trace_index + 1:]
        candidates = set()
        for _, left, right in Q_letter(trace[slot]):
            for original in orientations(letters + (left, right)):
                sign, word = traces.so_canon(spectators + (original,))
                if sign:
                    candidates.add(word)
        return tuple(sorted(candidates))
