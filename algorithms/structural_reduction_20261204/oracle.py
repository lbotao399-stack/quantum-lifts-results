"""Executable coefficient oracle for every node of the complete native chain.

The certified output is a finite operator DAG. This module evaluates any
requested coefficient, including the whole-chain singlet projection. It
does not enumerate that DAG's entire expanded polynomial. The complete
certificate checker proves its universal homotopy and quotient identities.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import json
import sys

from bootstrap import HERE, native
native()
sys.path.insert(0, str(HERE.parent / 'native_solver_20261204'))
from source import Source
from cyclic_relations import CyclicDressedRelation
from so11_algebra import natural_leading_terms
from mixed_incoming import so_canon
from orthogonal_glueball_adjoint_replay import parents
from orthogonal_glueball_first_pair import orientations
from orthogonal_glueball_second_pair import tree_split
from rank_four_lowered_replay import Q1d_multi
from singlet_chain_projection import generator
from fortuity.full.letters import Q_letter


def native_word(value):
    return tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace) for trace in value)


def weight(word):
    return tuple(sum((a, b, *(int(i in theta) for i in range(3)))[axis]
                     for trace in word for a, b, theta in trace) for axis in range(5))


class NativeChain:
    def __init__(self, work):
        work = Path(work)
        self.packet = json.loads((work / 'certificate.json').read_text())
        self.relation_case = json.loads((work / 'relations.json').read_text())
        self.source = Source(json.loads((work / 'source.json').read_text()))
        self.power, self.colours = self.packet['power'], self.packet['colours']
        correction = self.packet['first_correction']
        self.coefficients = dict(zip(correction['selected_rows'], map(Fraction, correction['coefficients'])))
        self.relations = {}
        for index in self.coefficients:
            spec = dict(self.relation_case['rows'][index]['spec'])
            spec['pattern'] = tuple(spec['pattern'])
            self.relations[index] = CyclicDressedRelation(self.power, spec)
        inventory = self.packet['whole_chain_and_dual_projection']['complete_partition_inventory']
        self.projector_factors = tuple((kind, value) for kind in ('flavour', 'dotted')
                                       for value in inventory[kind]['nonzero_eigenvalues'])

    def charges(self, stage):
        return (self.power - 3 + stage, self.power - 3 + stage,
                3 - stage, 3 - stage, 3 - stage)

    @lru_cache(16384)
    def first_jet_input(self, stage, word):
        from orthogonal_glueball_third_pair import encode
        if stage not in range(4):
            raise ValueError('The complete chain has stages0,1,2,3.')
        if weight(word) != self.charges(stage):
            return Fraction()
        if any(a + b + len(theta) != 1 for trace in word for a, b, theta in trace):
            return Fraction()
        if stage == 0:
            return self.source.coefficient(word)
        if stage == 1:
            return (sum(value * self.relations[index].coefficient(encode(word))
                        for index, value in self.coefficients.items())
                    - self.quantum_coefficient(0, word))
        return -self.quantum_coefficient(stage - 1, word)

    @lru_cache(16384)
    def quantum_coefficient(self, stage, word):
        result = Fraction()
        for parent in parents([word], active_even=False):
            incidence = Fraction()
            for raw, value in Q1d_multi(parent, self.colours, 'SO_odd').items():
                sign, target = so_canon(raw)
                if sign and target == word:
                    incidence += sign * value
            if incidence:
                result += incidence * self.coefficient(stage, parent)
        return result

    @lru_cache(16384)
    def coefficient(self, stage, parent):
        """Every coefficient of the unprojected native correction recipe."""
        if stage not in range(4):
            raise ValueError('The complete chain has stages0,1,2,3.')
        if weight(parent) != self.charges(stage) or sum(map(len, parent)) != 2 * self.power + 2 - stage:
            return Fraction()
        if so_canon(parent) != (1, parent):
            raise ValueError('A coefficient query must use the native canonical word.')
        if stage == 0:
            return sum(value * self.first_jet_input(0, word)
                       for word, value in natural_leading_terms(parent).items())
        result = Fraction()
        for word in self.inverse_tree_candidates(parent):
            homotopy, _ = tree_split(word)
            incidence = homotopy.get(parent, 0)
            if incidence:
                result += incidence * self.first_jet_input(stage, word)
        return result

    @staticmethod
    @lru_cache(8192)
    def inverse_tree_candidates(parent):
        """Complete finite inverse merge set, followed by literal incidence."""
        locations = [(i, j) for i, trace in enumerate(parent) for j, (a, b, theta) in enumerate(trace)
                     if a + b + len(theta) == 2]
        if len(locations) != 1 or any(a + b + len(theta) > 2 for trace in parent for a, b, theta in trace):
            return ()
        trace_index, slot = locations[0]
        trace = parent[trace_index]
        remaining = trace[:slot] + trace[slot + 1:]
        spectators = parent[:trace_index] + parent[trace_index + 1:]
        candidates = set()
        for _, left, right in Q_letter(trace[slot]):
            for original in orientations(remaining + (left, right)):
                sign, word = so_canon(spectators + (original,))
                if sign:
                    candidates.add(word)
        return tuple(sorted(candidates))

    @staticmethod
    @lru_cache(8192)
    def inverse_generator(word, kind, row, column):
        """Enumerate every inverse letter action, then check exact incidence."""
        if row == column:
            degree = sum(int(row in theta) if kind == 'flavour' else (a, b)[row]
                         for trace in word for a, b, theta in trace)
            return {word: degree} if degree else {}
        candidates = set()
        for factor, trace in enumerate(word):
            for position, (a, b, theta) in enumerate(trace):
                if kind == 'flavour':
                    if row not in theta or column in theta:
                        continue
                    changed = (a, b, tuple(sorted(column if i == row else i for i in theta)))
                else:
                    degrees = [a, b]
                    if not degrees[row]:
                        continue
                    degrees[row] -= 1
                    degrees[column] += 1
                    changed = (*degrees, theta)
                replaced = trace[:position] + (changed,) + trace[position + 1:]
                sign, candidate = so_canon(word[:factor] + (replaced,) + word[factor + 1:])
                if sign:
                    candidates.add(candidate)
        answer = {}
        for candidate in candidates:
            incidence = generator({candidate: Fraction(1)}, kind, row, column).get(word, 0)
            if incidence:
                answer[candidate] = incidence
        return answer

    @staticmethod
    @lru_cache(8192)
    def inverse_casimir(word, kind):
        size = 3 if kind == 'flavour' else 2
        answer = Counter()
        for row in range(size):
            for column in range(size):
                for middle, left in NativeChain.inverse_generator(word, kind, row, column).items():
                    for source, right in NativeChain.inverse_generator(middle, kind, column, row).items():
                        answer[source] += size * left * right
        degree = sum(len(theta) if kind == 'flavour' else a + b
                     for trace in word for a, b, theta in trace)
        answer[word] -= degree * degree
        return {source: value for source, value in answer.items() if value}

    @lru_cache(32768)
    def projected_coefficient(self, stage, parent, factors=None):
        """Every coefficient of the explicit whole-chain finite projector."""
        if factors is None:
            factors = len(self.projector_factors)
        if factors == 0:
            return self.coefficient(stage, parent)
        if not 0 < factors <= len(self.projector_factors):
            raise ValueError('Invalid projector prefix')
        kind, eigenvalue = self.projector_factors[factors - 1]
        return (self.projected_coefficient(stage, parent, factors - 1)
                - sum((value * self.projected_coefficient(stage, source, factors - 1)
                       for source, value in self.inverse_casimir(parent, kind).items()), Fraction()) / eigenvalue)


def verify_projector_transposes():
    """Complete small tensor banks including every divided second-jet type."""
    from itertools import product
    from singlet_chain_projection import casimir
    first = ((1, 0, ()), (0, 1, ()), (0, 0, (0,)), (0, 0, (1,)), (0, 0, (2,)))
    second = tuple((a, b, theta) for a in range(3) for b in range(3)
                   for theta in ((), (0,), (1,), (2,), (0, 1), (0, 2), (1, 2))
                   if a + b + len(theta) == 2)
    assert len(second) == 12
    raw = [((a, b),) for a, b in product(first, repeat=2)]
    raw += [((a, b, c),) for a, b, c in product(first, repeat=3)]
    raw += [((a, b),) for a in first for b in second]
    raw += [((a, b, c),) for a, b in product(first, repeat=2) for c in second]
    raw += [((a, b), (c, d)) for a, b, c, d in product(first, repeat=4)]
    bank = {word for candidate in raw for sign, word in [so_canon(candidate)] if sign}
    checked = casimir_columns = 0
    for kind, size in (('flavour', 3), ('dotted', 2)):
        for row in range(size):
            for column in range(size):
                expected = defaultdict(dict)
                for source in bank:
                    for target, value in generator({source: Fraction(1)}, kind, row, column).items():
                        assert target in bank
                        expected[target][source] = value
                for target in bank:
                    assert NativeChain.inverse_generator(target, kind, row, column) == expected.get(target, {})
                    checked += 1
        expected = defaultdict(dict)
        for source in bank:
            for target, value in casimir({source: Fraction(1)}, kind).items():
                assert target in bank
                expected[target][source] = value
        for target in bank:
            assert NativeChain.inverse_casimir(target, kind) == expected.get(target, {})
            casimir_columns += 1
    return {'complete_control_words': len(bank), 'generator_transpose_columns': checked,
            'Casimir_transpose_columns': casimir_columns, 'all_second_jet_types': len(second)}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--stage', type=int, required=True)
    parser.add_argument('--word', required=True, help='One literal native word as JSON')
    parser.add_argument('--unprojected', action='store_true')
    args = parser.parse_args()
    chain = NativeChain(args.work)
    word = native_word(json.loads(args.word))
    value = chain.coefficient(args.stage, word) if args.unprojected else chain.projected_coefficient(args.stage, word)
    print(str(value))
