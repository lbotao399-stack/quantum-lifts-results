#!/usr/bin/env python3
"""Exact symbolic Sp Cartan restriction in the unchanged native trace units.

The returned keys are sorted products of formal positive-colour power sums.
Their letters are the original (a,b,theta) tuples. Each surviving native
symplectic trace contributes the literal coefficient 2 from its paired
diagonal colours; that factor is retained in the returned coefficient.

No finite colour count or presumed finite-rank Cartan injectivity is used.
When adjoining these coordinates to Q0 coordinates, callers must tag the
two coordinate spaces separately, even if the underlying tuple keys agree.
"""
from collections import Counter
from functools import lru_cache


def odd(letter):
    return (1 + len(letter[2])) % 2


@lru_cache(maxsize=65536)
def cartan_trace(trace):
    """Return (native coefficient, sorted power-sum monomial), or (0,())."""
    if not trace:
        raise ValueError("An empty trace depends on the colour count and is not a native connected generator.")
    if len(trace) % 2:
        return 0, ()
    fermions = [letter for letter in trace if odd(letter)]
    if len(set(fermions)) != len(fermions):
        return 0, ()
    inversions = sum(first > second for index, first in enumerate(fermions)
                     for second in fermions[index + 1:])
    return 2 * (-1) ** inversions, tuple(sorted(trace))


def cartan_word(word):
    """Exact normal form of one native multitrace, with all Koszul signs."""
    coefficient = 1
    traces = []
    fermionic_traces = []
    for trace in word:
        factor, monomial = cartan_trace(tuple(trace))
        if not factor:
            return 0, ()
        coefficient *= factor
        traces.append(monomial)
        if sum(odd(letter) for letter in monomial) % 2:
            fermionic_traces.append(monomial)
    if len(set(fermionic_traces)) != len(fermionic_traces):
        return 0, ()
    inversions = sum(first > second for index, first in enumerate(fermionic_traces)
                     for second in fermionic_traces[index + 1:])
    return coefficient * (-1) ** inversions, tuple(sorted(traces))


def cartan(row):
    """Restrict every coefficient of a sparse native polynomial exactly.

    `row` maps tuples of native traces to integer/rational coefficients.
    The same arithmetic type is preserved. Callers working over a prime
    field may reduce this exact result modulo their registered prime.
    The empty multitrace maps to the unit, as required by multiplicativity.
    """
    result = Counter()
    for word, coefficient in row.items():
        factor, monomial = cartan_word(word)
        if factor:
            result[monomial] += coefficient * factor
    return {word: value for word, value in result.items() if value}


def joint_image(row, q):
    """The complete direct-sum map; tags prevent coordinate collisions."""
    result = {("Q0", word): value for word, value in q(row).items() if value}
    result.update({("Cartan", word): value for word, value in cartan(row).items() if value})
    return result
