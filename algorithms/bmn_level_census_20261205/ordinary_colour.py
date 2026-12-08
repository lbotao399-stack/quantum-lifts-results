"""Ordinary BMN cochain dimensions by symmetric and exterior adjoint powers."""
from collections import Counter
from functools import cache
from itertools import product

from two_impurity import root_data


def counts(group, weight):
    roots, degrees = root_data(group)
    rank = len(degrees)
    zero = (0,)*rank
    unit = {zero: 1}
    adjoint = [zero]*rank + roots + [tuple(-i for i in w) for w in roots]
    last = max(weight)
    powers = {}
    for odd in (False, True):
        table = [Counter() for _ in range(last+1)]
        table[0].update(unit)
        for w in adjoint:
            order = range(last, 0, -1) if odd else range(1, last+1)
            for n in order:
                for v, multiplicity in table[n-1].items():
                    table[n][tuple(i+j for i, j in zip(v, w))] += multiplicity
        powers[odd] = table
    denominator = Counter(unit)
    for root in roots:
        previous = list(denominator.items())
        for v, value in previous:
            denominator[tuple(i+j for i, j in zip(v, root))] -= value
    denominator = {tuple(-i for i in w): n for w, n in denominator.items() if n}

    @cache
    def singlets(even, odd):
        factors = [powers[False][n] for n in even] + [powers[True][n] for n in odd]
        character = unit
        for factor in sorted(factors, key=len):
            new = Counter()
            for v, a in character.items():
                for w, b in factor.items():
                    new[tuple(i+j for i, j in zip(v, w))] += a*b
            character = new
        result = sum(n*character.get(w, 0) for w, n in denominator.items())
        if result < 0:
            raise ArithmeticError("Negative colour-singlet multiplicity")
        return result

    result = Counter()
    for strength in range(min(weight)+1):
        remaining = [x-strength for x in weight]
        limits = [min(remaining[j] for j in range(3) if j != i) for i in range(3)]
        for fermions in product(*(range(n+1) for n in limits)):
            number = sum(fermions)
            scalars = [x-number+n for x, n in zip(remaining, fermions)]
            if min(scalars) < 0:
                continue
            even = tuple(sorted(n for n in [strength, *scalars] if n))
            odd = tuple(sorted(n for n in fermions if n))
            result[number + 2*strength] += singlets(even, odd)
    return [result[s] for s in range(max((s for s in result if result[s]), default=-1)+1)]
