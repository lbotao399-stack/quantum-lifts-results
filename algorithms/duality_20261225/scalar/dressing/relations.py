"""Rational weight-by-weight ranks for the mixed relations and their variations.

An input tuple has a cubic primitive followed by a multiset of traces.
A letter in a word is one polarization slot. The detector is multiplied by
three throughout for computation of its kernel. Dictionaries store one
weight at a time, so only the linear output label needs to be retained.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from math import factorial
from flint import fmpq, fmpq_mat

if not __debug__:
    raise RuntimeError("enable assertions")

ABC = "xyz"


def clean(d):
    return {i: c for i, c in d.items() if c}


def add(*rows):
    d = Counter()
    for row, coef in rows:
        for k, v in row.items():
            d[k] += coef * v
    return clean(d)


def sorted_word(*args):
    return "".join(sorted("".join(args)))


@cache
def words(k):
    return ["".join(i) for i in combinations_with_replacement(ABC, k)]


def remove(v, i):
    t = v.index(i)
    return v[:t] + v[t + 1 :]


def multiply(a, b):
    return (a[0],) + tuple(
        sorted(a[1:] + (b,), key=lambda s: (len(s), s), reverse=True)
    )


def detector(a):
    return {i: a[0].count(i) * 2 ** (len(a) - 1) for i in sorted(set(a[0]))}


def evaluate(r):
    out = Counter()
    for a, c in r.items():
        for i, h in detector(a).items():
            out[i] += h * c
    return clean(out)


def relations(w, section):
    # Solve for one inverse on the three possible output letters.
    pivots = {}
    for a in words(3):
        for c in words(2):
            if sorted_word(a, c) != w:
                continue
            v = detector((a, c))
            u = {(a, c): 1}
            for i, (f, h) in pivots.items():
                t = v.get(i, 0)
                v = add((v, 1), (f, -t))
                u = add((u, 1), (h, -t))
            if not v:
                assert not evaluate(u)
                yield u
                continue
            i = min(v)
            q = Fraction(1, v[i])
            pivots[i] = add((v, q)), add((u, q))
    assert len(pivots) == len(set(w))
    for i in pivots:
        v = {i: 1}
        u = {}
        for h, (y, z) in pivots.items():
            t = v.get(h, 0)
            v = add((v, 1), (y, -t))
            u = add((u, 1), (z, t))
        assert not v and evaluate(u) == {i: 1}
        section[i, w] = u


def currents():
    # Monomials with the differentiated variable absent, then differences
    # whose contractions cancel. There are 12 of each.
    for x in words(3):
        for i in ABC:
            if i not in x:
                yield [(x, i, 1)]
    for x in words(2):
        for i in "xy":
            yield [
                (sorted_word(x, i), i, Fraction(1, x.count(i) + 1)),
                (sorted_word(x, "z"), "z", Fraction(-1, x.count("z") + 1)),
            ]


def vary(row, C, section):
    out = Counter()
    for a, h in row.items():
        t = a[0]
        for x, i, q in C:
            # Keep one primitive slot as the output. Vary either remaining
            # slot and pull back from the degree-one detected module.
            for j, y in enumerate(t):
                rest = t[:j] + t[j + 1 :]
                if i not in rest:
                    continue
                key = y, sorted_word(remove(rest, i), x, y)
                for b, c in section[key].items():
                    term = b
                    for f in a[1:]:
                        term = multiply(term, f)
                    out[term] += h * q * c * rest.count(i)
            for j, y in enumerate(a[1:], 1):
                if i in y:
                    b = sorted_word(remove(y, i), x)
                    out[multiply(a[:j] + a[j + 1 :], b)] += q * h * y.count(i)
    return clean(out)


def matrices(k):
    out = defaultdict(list)

    def populate(a, n, limit):
        if not n:
            out[sorted_word(*a)].append(a)
        for r in range(1, min(n, limit) + 1):
            for x in words(2 * r):
                if len(a) == 1 or (len(x), x) <= (len(a[-1]), a[-1]):
                    populate(a + (x,), n - r, r)

    for p in words(3):
        populate((p,), k, k)
    return out


def polarize(a):
    c = 1
    for v in a:
        c *= factorial(len(v))
        for i in ABC:
            c //= factorial(v.count(i))
    if len(a) == 2:
        return -2 * c
    return c * (1 if a[1] == a[2] else 2)


def rank(V, X):
    def entry(a, r):
        v = r.get(a, 0)
        return fmpq(v.numerator, v.denominator)

    return fmpq_mat(len(V), len(X), [entry(a, r) for a in V for r in X]).rank()


def step(k, old, section):
    groups = matrices(k)
    block = defaultdict(list)

    def save(z):
        if not z:
            return
        ws = {sorted_word(*a) for a in z}
        assert len(ws) == 1 and not evaluate(z)
        block[ws.pop()].append(z)

    for z in old:
        for x in words(2):
            save({multiply(a, x): c for a, c in z.items()})
        for C in currents():
            save(vary(z, C, section))
    assert set(block) <= set(groups)
    initial = sum(rank(v, block[w]) for w, v in groups.items())
    if k == 2:
        for v in groups.values():
            save({a: polarize(a) for a in v})
    count = 0
    total = 0
    for w, v in groups.items():
        n = rank(v, block[w])
        assert len(v) - n == len(set(w))
        count += len(v)
        total += n
    print(
        "degree",
        k,
        "columns",
        count,
        "before",
        initial,
        "after",
        total,
        "detected",
        count - total,
    )
    assert (count, initial, total) == {2: (360, 240, 276), 3: (1740, 1605, 1605)}[k]
    return [r for rows in block.values() for r in rows]


def verify():
    section = {}
    rows = [r for w in words(5) for r in relations(w, section)]
    assert len(rows) == 15 and len(section) == 45 and len(list(currents())) == 24
    print(
        "quadratic kernel",
        len(rows),
        "detected",
        len(section),
        "currents",
        len(list(currents())),
    )
    step(3, step(2, rows, section), section)


if __name__ == "__main__":
    verify()
