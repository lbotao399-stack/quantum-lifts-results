"""The complete one-loop defect on the cubic-determinant source in SO(15) to SO(13)."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import gzip
from itertools import product
import json
from math import factorial, prod

from flint import fmpq_mat
from mixed_incoming import so_canon
from orthogonal_glueball_first_pair import (
    GHOSTS, PHI, PfaffianCoefficient, orientations, single_quantum,
)
from orthogonal_glueball_relation_span import determinant
from orthogonal_odd_trace_primitive import primitive
from rank_four_lowered_replay import Q1d_multi, terminal
from terminal_commutators import words


def letters(counts):
    return tuple(letter for letter, count in zip(GHOSTS + PHI, counts)
                 for _ in range(count))


def direct_coordinate(target, pfaffian):
    """Apply the native charge to whole multitraces, including all Koszul signs."""
    relations = set()
    for active in set(target):
        if active[:2] != (1, 1):
            continue
        spectators = list(target)
        spectators.remove(active)
        choices = [orientations(PHI + letters((0, 0, *active[2:])))]
        choices.extend(orientations(letters(block)) for block in spectators)
        for all_traces in product(*choices):
            orientation, word = so_canon(all_traces)
            if orientation:
                relations.add(word)
    value = Fraction()
    for relation in sorted(relations):
        coefficient = pfaffian.coefficient(relation)
        if not coefficient:
            continue
        for source, scale in primitive(relation).items():
            for dimension, sign in ((15, 1), (13, -1)):
                for image, entry in Q1d_multi(source, dimension, 'SO_odd').items():
                    orientation, reduced = terminal(image)
                    if reduced == target:
                        value += coefficient * scale * sign * orientation * entry
    return value


def defect_coordinates(basis, pfaffian):
    # Only an empty closed colour loop depends on the defining dimension.
    # Both active inputs then belong to one trace. A surviving sorted active
    # trace contains the two output ghosts and its remaining letters are scalars.
    @lru_cache(None)
    def spectator(counts):
        entries = Counter()
        for word in orientations(letters(counts)):
            sign, reduced = terminal((word,))
            if sign:
                assert reduced == (counts,)
                for marker, entry in pfaffian.trace(word).items():
                    entries[marker] += sign * entry
        return {key: value for key, value in entries.items() if value}

    @lru_cache(None)
    def product_of_spectators(blocks):
        if not blocks:
            return {(0, 0, 0): 1}
        return pfaffian.multiply(product_of_spectators(blocks[:-1]), spectator(blocks[-1]))

    @lru_cache(None)
    def active_trace(counts):
        entries = Counter()
        for word in orientations(PHI + letters((0, 0, *counts[2:]))):
            coefficient = (single_quantum(15, word).get((counts,), 0)
                           - single_quantum(13, word).get((counts,), 0))
            if coefficient:
                for marker, entry in pfaffian.trace(word).items():
                    entries[marker] += coefficient * entry
        return {key: value for key, value in entries.items() if value}

    result = []
    for target in basis:
        value = Fraction()
        for active in sorted({block for block in target if block[:2] == (1, 1)}):
            spectators = list(target)
            spectators.remove(active)
            entries = pfaffian.multiply(active_trace(active), product_of_spectators(tuple(spectators)))
            coefficient = sum(weight * entries.get((63, marker, 1), 0)
                              for marker, weight in pfaffian.weights.items())
            # Six odd markers and the trace-exponential multiplicities.
            value -= Fraction(coefficient, prod(factorial(n) for n in Counter(spectators).values()))
        result.append(value)
    return result


def verify(dual):
    power = 7
    basis = words((5, 5, 2, 2, 2))
    pfaffian = PfaffianCoefficient(3, 1)
    defect = defect_coordinates(basis, pfaffian)
    archive = dual / 'orthogonal_glueballs/so11_j36/relations13.json.gz'
    specs = json.loads(gzip.decompress(archive.read_bytes()))['independent']
    assert [row['index'] for row in specs] == [0, 1, 2]
    rows = []
    for row in specs:
        relation = determinant(power, row['spec'])
        assert relation.pf_degree == 14
        rows.append([relation.commuting_coefficient(target) for target in basis])
        relation.clear()
    assert len(basis) == 257 and sum(bool(entry) for entry in defect) == 122
    assert all(delta == -120 * rel for delta, rel in zip(defect, rows[2], strict=True))
    assert (defect[0], rows[2][0]) == (180, Fraction(-3, 2))
    for array in (rows, [*rows, defect]):
        assert fmpq_mat([[str(entry) for entry in row] for row in array]).rank() == 1
    for index, expected in ((0, 180), (2, -2520), (6, 5040), (10, 5040), (255, -604800)):
        assert direct_coordinate(basis[index], pfaffian) == defect[index] == expected
    print("SO(15) to SO(13): 257 coordinates, 122 nonzero, defect = -120 times Pfaffian row 2.")
