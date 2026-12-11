"""Complete literal transpose of tree_split, including sorted spectators.

Only inverse incidence is generated here. Every retained coefficient is
obtained from the unchanged full forward homotopy on one canonical word.
There is no cochain averaging, covariance assumption or symmetry filter.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'structural_reduction_20261204'))
from bootstrap import native
native()

from mixed_incoming import so_canon
from fortuity.full.letters import Q_letter, is_ferm
from orthogonal_glueball_first_pair import orientations
from orthogonal_glueball_second_pair import tree_split


def first_jet(letter):
    return letter[0] + letter[1] + len(letter[2]) == 1


def second_jet(letter):
    return letter[0] + letter[1] + len(letter[2]) == 2


@lru_cache(64)
def comparison_schedule(length):
    return tuple((end, slot) for end in range(length - 1, 0, -1) for slot in range(end))


def dihedral_presentations(trace):
    return {ordered[cut:] + ordered[:cut]
            for ordered in (trace, trace[::-1]) for cut in range(len(trace))}


def split_pairs(jet):
    coefficients = Counter()
    for coefficient, left, right in Q_letter(jet):
        if first_jet(left) and first_jet(right):
            coefficients[left, right] += coefficient
    return tuple(pair for pair, coefficient in sorted(coefficients.items()) if coefficient)


def reverse_comparisons(state, schedule, count):
    """All literal preimages of the first count ascending comparators.

    A strict ordered output has exactly two possible inputs; an equal output
    has one. An inverted output has none. The reverse path determines every
    prior comparison, so no permutation sampling is involved.
    """
    if count == 0:
        yield state
        return
    slot = schedule[count - 1][1]
    left, right = state[slot:slot + 2]
    if left > right:
        return
    yield from reverse_comparisons(state, schedule, count - 1)
    if left != right:
        changed = state[:slot] + (right, left) + state[slot + 2:]
        yield from reverse_comparisons(changed, schedule, count - 1)


@lru_cache(4096)
def odd_active_preimages(trace):
    """Inverse fixed reversal schedule used by the first-odd-trace branch."""
    length = len(trace) + 1
    if length % 2 != 1:
        return ()
    presentations = {}
    for oriented in dihedral_presentations(trace):
        slot = next(index for index, letter in enumerate(oriented) if second_jet(letter))
        presentations.setdefault(slot, []).append(oriented)
    sources = set()
    permutation = list(range(length))
    for _, slot in comparison_schedule(length):
        for oriented in presentations.get(slot, ()):
            for left, right in split_pairs(oriented[slot]):
                # The odd primitive merges every unequal pair and every
                # repeated odd pair before its unconditional swap.
                if left == right and not is_ferm(left):
                    continue
                middle = oriented[:slot] + (left, right) + oriented[slot + 1:]
                original = [None] * length
                for current, before in enumerate(permutation):
                    original[before] = middle[current]
                sources.add(tuple(original))
        permutation[slot], permutation[slot + 1] = permutation[slot + 1], permutation[slot]
    return tuple(sorted(sources))


@lru_cache(4096)
def even_active_preimages(trace):
    """All inverse conditional-sort merges and first repeated-odd merges."""
    length = len(trace) + 1
    if length % 2:
        return ()
    schedule = comparison_schedule(length)
    sources = set()
    for oriented in dihedral_presentations(trace):
        slot = next(index for index, letter in enumerate(oriented) if second_jet(letter))
        for left, right in split_pairs(oriented[slot]):
            middle = oriented[:slot] + (left, right) + oriented[slot + 1:]
            if left > right:
                for step, (_, event_slot) in enumerate(schedule):
                    if event_slot == slot:
                        sources.update(reverse_comparisons(middle, schedule, step))
            if left == right and is_ferm(left) and middle == tuple(sorted(middle)):
                repeated = next((index for index in range(length - 1)
                    if middle[index] == middle[index + 1] and is_ferm(middle[index])), None)
                if repeated == slot:
                    sources.update(reverse_comparisons(middle, schedule, len(schedule)))
    return tuple(sorted(sources))


@lru_cache(4096)
def possible_spectators(trace):
    """Expand exactly the traces that could already have been fully sorted.

    An earlier trace must be ascending with no repeated odd letter; otherwise
    the forward algorithm either has not reached this form or already stopped.
    Later spectators stay literal. Keeping the union of both possibilities
    avoids assuming which factor position was active before canonicalization.
    """
    if trace != tuple(sorted(trace)):
        return (trace,)
    if any(left == right and is_ferm(left) for left, right in zip(trace, trace[1:])):
        return (trace,)
    return orientations(trace)


def inverse_candidates(parent):
    """A proved complete raw canonical support superset for the full homotopy."""
    if so_canon(parent) != (1, parent):
        raise ValueError('The inverse requires a nonzero canonical native parent')
    active = [(factor, slot) for factor, trace in enumerate(parent)
              for slot, letter in enumerate(trace) if second_jet(letter)]
    if len(active) != 1 or any(not (first_jet(letter) or second_jet(letter))
                              for trace in parent for letter in trace):
        raise ValueError('The inverse requires exactly one second jet and otherwise first jets')
    factor = active[0][0]
    trace = parent[factor]
    spectators = parent[:factor] + parent[factor + 1:]
    if len(trace) % 2 == 0:
        # The primitive changes only its chosen odd trace. Its spectators
        # are never sorted; the forward evaluation also enforces first-odd.
        traces = odd_active_preimages(trace)
        choices = [(spectator,) for spectator in spectators]
    else:
        if any(len(spectator) % 2 for spectator in spectators):
            return ()
        traces = even_active_preimages(trace)
        choices = [possible_spectators(spectator) for spectator in spectators]
    candidates = set()
    for earlier_or_later in product(*choices):
        for original in traces:
            sign, source = so_canon(earlier_or_later + (original,))
            if sign:
                candidates.add(source)
    return tuple(sorted(candidates))


def transpose(parent):
    """Every exact coefficient from a canonical first-jet word to parent."""
    result = {}
    for source in inverse_candidates(parent):
        homotopy, _ = tree_split(source)
        coefficient = homotopy.get(parent, 0)
        if coefficient:
            result[source] = coefficient
    return result


def clear():
    odd_active_preimages.cache_clear()
    even_active_preimages.cache_clear()
    possible_spectators.cache_clear()
