"""Uniform exact symplectic trace identities from antisymmetric contractions.

Each adjoint slot has two symmetric fundamental ports. A Pfaffian on
2*N+2 ports vanishes in the defining 2*N-dimensional representation.
The output uses the caller's unchanged native trace canonicalizer.
"""
from __future__ import annotations

from collections import Counter
from functools import lru_cache
from itertools import combinations
import random


@lru_cache(None)
def pfaffian_matchings(ports):
    """All oriented perfect matchings with their literal Pfaffian signs."""
    ports = tuple(ports)
    if len(ports) % 2 or len(set(ports)) != len(ports):
        raise ValueError("Pfaffian ports must be distinct and even in number")
    if not ports:
        return ((1, ()),)
    first, result = ports[0], []
    for position in range(1, len(ports)):
        second = ports[position]
        remaining = ports[1:position] + ports[position + 1:]
        for sign, edges in pfaffian_matchings(remaining):
            result.append(((-1) ** (position - 1) * sign,
                           ((first, second),) + edges))
    return tuple(result)


def validate_matching(edges, ports):
    ports = set(ports)
    used = []
    for edge in edges:
        if len(edge) != 2 or edge[0] >= edge[1]:
            raise ValueError("Every edge uses increasing distinct port indices")
        used.extend(edge)
    if len(used) != len(set(used)) or set(used) != ports:
        raise ValueError("A perfect matching must cover its exact port set once")


def pairing_to_traces(edges, letters, parities):
    """Contract two-port symmetric tensors into graded native matrix traces.

    Edge orientation contributes the antisymmetry of the inverse symplectic
    form. Reordering the original slot order into cycle order contributes
    the Grassmann sign. No scalar normalization is introduced.
    """
    size = len(letters)
    if len(parities) != size or any(p not in (0, 1) for p in parities):
        raise ValueError("One Boolean parity is required per adjoint slot")
    validate_matching(edges, range(2 * size))
    mate = {a: b for a, b in edges}
    mate.update({b: a for a, b in edges})
    visited, cycles, vertex_order, sign = set(), [], [], 1
    for first in range(size):
        if first in visited:
            continue
        vertex, incoming, cycle = first, 2 * first, []
        while True:
            if vertex in visited:
                raise AssertionError("Pairing did not close a disjoint cycle")
            visited.add(vertex)
            cycle.append(letters[vertex])
            vertex_order.append(vertex)
            outgoing = incoming ^ 1
            following = mate[outgoing]
            if outgoing > following:
                sign = -sign
            vertex, incoming = following // 2, following
            if vertex == first:
                assert incoming == 2 * first
                break
        cycles.append(tuple(cycle))
    inversions = sum(parities[a] and parities[b] and a > b
                     for i, a in enumerate(vertex_order) for b in vertex_order[i + 1:])
    sign *= (-1) ** inversions
    return sign, tuple(cycles)


def relation(rank, letters, selected_vertices, remaining_matching, canonical, parity):
    """One exact finite-rank identity, in the caller's canonical trace words.

    ``canonical(word)`` must return ``(sign, canonical_word)``; a zero sign
    drops an identically zero trace word. ``parity(letter)`` returns 0 or 1.
    Selecting both ports of one symmetric adjoint tensor vanishes termwise
    under antisymmetrization, so the useful choices use distinct vertices.
    """
    if rank < 3:
        raise ValueError("The public symplectic domain starts at rank three")
    letters = tuple(letters)
    selected_vertices = tuple(sorted(selected_vertices))
    if len(selected_vertices) != 2 * rank + 2 or len(set(selected_vertices)) != len(selected_vertices):
        raise ValueError("Exactly 2*N+2 distinct adjoint slots are required")
    if any(i < 0 or i >= len(letters) for i in selected_vertices):
        raise ValueError("Selected adjoint slot is out of range")
    selected = tuple(2 * i for i in selected_vertices)
    rest = tuple(i for i in range(2 * len(letters)) if i not in set(selected))
    remaining_matching = tuple(tuple(edge) for edge in remaining_matching)
    validate_matching(remaining_matching, rest)
    parities = tuple(int(parity(letter)) for letter in letters)
    result = Counter()
    for pfaffian_sign, edges in pfaffian_matchings(selected):
        trace_sign, word = pairing_to_traces(edges + remaining_matching, letters, parities)
        canonical_sign, word = canonical(word)
        if canonical_sign:
            result[word] += pfaffian_sign * trace_sign * canonical_sign
    return {word: coefficient for word, coefficient in result.items() if coefficient}


def recipes(rank, letters, seed, maximum):
    """Deterministic finite stream of exact identities; exhaustion is unknown.

    The stream never supplies a rank or a physical answer. It first uses a
    simple matching for every inequivalent selected-letter multiset, then
    pseudorandom complementary matchings. Completeness is accepted only
    after independent rank saturation against the exact character count.
    """
    count = len(letters)
    if rank < 3 or maximum < 0:
        raise ValueError("Unsupported rank or negative recipe budget")
    if count < 2 * rank + 2:
        return
    selections, seen = [], set()
    for selected in combinations(range(count), 2 * rank + 2):
        signature = tuple(letters[i] for i in selected)
        if signature not in seen:
            seen.add(signature)
            selections.append(selected)
    rng, emitted, seen_recipes = random.Random(seed), 0, set()
    for trial in range(maximum):
        selected = selections[trial % len(selections)]
        ports = [i for i in range(2 * count) if i not in {2 * j for j in selected}]
        if trial >= len(selections):
            rng.shuffle(ports)
        edges = tuple(sorted(tuple(sorted(ports[j:j + 2])) for j in range(0, len(ports), 2)))
        key = (selected, edges)
        if key in seen_recipes:
            continue
        seen_recipes.add(key)
        yield {"selected_vertices": list(selected), "remaining_matching": [list(edge) for edge in edges],
               "stream_trial": trial, "seed": seed}
        emitted += 1
        if emitted >= maximum:
            return
