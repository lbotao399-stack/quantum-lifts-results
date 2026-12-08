"""Literal symplectic Pfaffian tensor identities in native trace coordinates.

No finite-rank relation is an input.  Vertices carry the symmetric tensor J X.
Every edge contracts an inverse symplectic form, oriented by its half-edge IDs.
The marked inverse forms are the full signed Pfaffian on 2N+2 indices.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
import math


@lru_cache(None)
def matchings(vertices):
    if not vertices:
        return ((1, ()),)
    result = []
    first, rest = vertices[0], vertices[1:]
    for j, second in enumerate(rest):
        for sign, pairs in matchings(rest[:j] + rest[j + 1:]):
            result.append(((-1) ** j * sign, ((first, second),) + pairs))
    return tuple(result)


def patterns(rank, length):
    marked = 2 * rank + 2
    excess = length - marked
    if excess < 0:
        return ()
    if excess > 2:
        raise ValueError("Only complete complementary patterns with at most two unmarked vertices are implemented.")
    paths = tuple((2 * i, 2 * i + 1) for i in range(rank + 1))
    if excess == 0:
        return ((paths, ()),)
    if excess == 1:
        return ((((0, marked, 1),) + paths[1:], ()),)
    return (
        (((0, marked, marked + 1, 1),) + paths[1:], ()),
        (((0, marked, 1), (2, marked + 1, 3)) + paths[2:], ()),
        (paths, ((marked, marked + 1),)),
    )


@lru_cache(None)
def contractions(rank, length, pattern):
    """Every signed contraction, before substituting letters or trace identities."""
    marked = 2 * rank + 2
    paths, cycles = patterns(rank, length)[pattern]
    fixed = []
    for path in paths:
        for j in range(len(path) - 1):
            left = 2 * path[j] + 1
            right = 2 * path[j + 1] + (1 if j + 1 == len(path) - 1 else 0)
            fixed.append(tuple(sorted((left, right))))
    for cycle in cycles:
        for j in range(len(cycle)):
            fixed.append(tuple(sorted((2 * cycle[j] + 1, 2 * cycle[(j + 1) % len(cycle)]))))
    result = []
    for pfaffian_sign, matching in matchings(tuple(range(marked))):
        edges = fixed + [(2 * a, 2 * b) for a, b in matching]
        assert len(edges) == length
        partner = {}
        for a, b in edges:
            assert a < b and a not in partner and b not in partner
            partner[a], partner[b] = b, a
        assert set(partner) == set(range(2 * length))
        seen, traces, edge_sign = set(), [], pfaffian_sign
        for vertex in range(length):
            if vertex in seen:
                continue
            start, incoming, trace = 2 * vertex, 2 * vertex, []
            while True:
                current = incoming // 2
                assert current not in seen
                seen.add(current)
                trace.append(current)
                outgoing = incoming ^ 1
                following = partner[outgoing]
                if outgoing > following:
                    edge_sign = -edge_sign
                incoming = following
                if incoming == start:
                    break
            traces.append(tuple(trace))
        order = tuple(v for trace in traces for v in trace)
        inversions = tuple((order[i], order[j]) for i in range(length) for j in range(i + 1, length)
                           if order[i] > order[j])
        result.append((edge_sign, tuple(traces), inversions))
    assert len(result) == math.prod(range(1, marked, 2))
    return tuple(result)


def relation(letters, rank, pattern, canonical):
    """Full polarized identity, with all Koszul and edge-orientation signs."""
    parity = tuple(int(len(letter[2]) % 2 == 0) for letter in letters)
    answer = Counter()
    for coefficient, cycles, inversions in contractions(rank, len(letters), pattern):
        coefficient *= (-1) ** sum(parity[i] * parity[j] for i, j in inversions)
        word = tuple(tuple(letters[i] for i in cycle) for cycle in cycles)
        sign, word = canonical(word)
        if sign:
            answer[word] += sign * coefficient
    return {word: value for word, value in answer.items() if value}


def dotted(row, raising, canonical):
    """Native divided-Taylor even dotted raising or lowering action."""
    result = Counter()
    for word, coefficient in row.items():
        for ti, trace in enumerate(word):
            for position, (a, b, theta) in enumerate(trace):
                if raising:
                    if not b:
                        continue
                    factor, letter = a + 1, (a + 1, b - 1, theta)
                else:
                    if not a:
                        continue
                    factor, letter = b + 1, (a - 1, b + 1, theta)
                changed = word[:ti] + (trace[:position] + (letter,) + trace[position + 1:],) + word[ti + 1:]
                sign, value = canonical(changed)
                if sign:
                    result[value] += coefficient * factor * sign
    return {word: value for word, value in result.items() if value}


def singlet(row, total_each_dotted, canonical):
    """Integer multiple of the exact spin-zero projector on weight zero.

    On dotted weight zero, F E has eigenvalue j(j+1).  The maximum spin is
    total_each_dotted.  This multiplies by product_j(j(j+1)-F E); no inverse
    is needed for a homogeneous relation, and no colour operation is used.
    """
    for spin in range(1, total_each_dotted + 1):
        action = dotted(dotted(row, True, canonical), False, canonical)
        merged = Counter({word: spin * (spin + 1) * value for word, value in row.items()})
        for word, value in action.items():
            merged[word] -= value
        row = {word: value for word, value in merged.items() if value}
        if not row:
            break
    if row:
        divisor = math.gcd(*row.values())
        if row[min(row)] < 0:
            divisor = -divisor
        row = {word: value // divisor for word, value in row.items()}
    return row
