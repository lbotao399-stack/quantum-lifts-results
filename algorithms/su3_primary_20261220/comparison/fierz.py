"""Independent colour sum. Eliminate one generator at a time by the two SU(3) trace identities."""

from collections import defaultdict, Counter
from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import factorial, prod
from candidate import terms, m


def cyclic(w):
    return min(w[i:] + w[:i] for i in range(len(w))) if w else ()


def normal(w):
    return tuple(sorted(cyclic(t) for t in w))


@cache
def colour(w):
    if not w:
        return Q(1)
    if not w[0]:
        return 3 * colour(w[1:])
    if any(len(t) == 1 for t in w):
        return Q(0)
    i = w[0][0]
    x = w[0][1:]
    if i in x:
        j = x.index(i)
        left = normal((x[:j], x[j + 1 :]) + w[1:])
        right = normal((x[:j] + x[j + 1 :],) + w[1:])
    else:
        k = next(k for k in range(1, len(w)) if i in w[k])
        h = w[k]
        j = h.index(i)
        y = h[j + 1 :] + h[:j]
        tail = w[1:k] + w[k + 1 :]
        left = normal((x + y,) + tail)
        right = normal((x, y) + tail)
    return colour(left) - colour(right) / 3


def split(lengths, x):
    v = iter(x)
    out = tuple(tuple(next(v) for j in range(k)) for k in lengths)
    assert next(v, None) is None
    return out


def order(w):
    indices = sorted(range(len(w)), key=lambda i: len(w[i]))
    letters = [x for i in indices for x in w[i]]
    sizes = tuple(len(w[i]) for i in indices)
    permutation = tuple(sorted(range(9), key=letters.__getitem__))
    count = sum(
        m.odd(letters[i]) * m.odd(letters[j])
        for n, i in enumerate(permutation)
        for j in permutation[:n]
        if j > i
    )
    count += sum(
        m.trace_parity(w[i]) * m.trace_parity(w[j])
        for n, i in enumerate(indices)
        for j in indices[:n]
        if j > i
    )
    return tuple(letters[i] for i in permutation), sizes, permutation, (-1) ** count


def weight(letters):
    return prod(
        Q(factorial(p + q + len(t) - 1), factorial(p) * factorial(q))
        for p, q, t in letters
    )


def wick():
    terms_by_flavour = defaultdict(list)
    for w, c in terms().items():
        g, h, u, s = order(w)
        assert (15 * c).denominator == 1
        terms_by_flavour[g].append((h, u, s * int(15 * c)))
    pairs = Counter()
    count = 0
    for g, rows in terms_by_flavour.items():
        steps = []
        for letter, n in Counter(g).items():
            ind = tuple(i for i, x in enumerate(g) if x == letter)
            assert len(ind) == n
            steps.append(
                [
                    (
                        perm,
                        (-1)
                        ** (
                            m.odd(letter)
                            * sum(
                                i > j for k, i in enumerate(perm) for j in perm[k + 1 :]
                            )
                        ),
                    )
                    for perm in permutations(ind)
                ]
            )
        r = weight(g)
        for seq in product(*steps):
            a = tuple(i for block, z in seq for i in block)
            s = prod(z for block, z in seq)
            for h, u, c in rows:
                for k, v, d in rows:
                    j = [0] * 9
                    for f in range(9):
                        j[8 - v[f]] = u[a[f]]
                    pairs[h, k, tuple(j)] += s * c * d * r
                    count += 1
    assert count == 1026660
    contraction = Counter()
    for (h, k, j), y in pairs.items():
        z = normal(split(h, range(9)) + split(k[::-1], j))
        contraction[z] += y
    ans = sum(y * colour(z) for z, y in contraction.items() if y) / 225
    print("physical Wick sum", count, len(contraction), ans, flush=True)
    assert ans > 0
    return ans


if __name__ == "__main__":
    wick()
