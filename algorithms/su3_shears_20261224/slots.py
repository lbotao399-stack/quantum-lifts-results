"""Native divided-slot identities and an independent signed-exchange check."""

from collections import Counter
from itertools import product, combinations_with_replacement
from math import factorial
from fractions import Fraction

# The first three slots are exterior, and the last two are divided.
LABELS = range(5)


def odd(i):
    return int(i < 3)


def remove(w, i):
    if not w[i]:
        return w, 0
    z = list(w)
    z[i] -= 1
    return tuple(z), (-1) ** sum(w[i + 1 : 3]) if i < 3 else 1


def add(w, i):
    if w[i] and i < 3:
        return w, 0
    z = list(w)
    z[i] += 1
    return tuple(z), (-1) ** sum(w[i + 1 : 3]) if i < 3 else z[i]


def lower(w, i):
    v, s = remove(w, i)
    return v, s * (sum(w) - 1)


def replace(w, i, j):
    v, s = remove(w, i)
    u, t = add(v, j)
    return u, s * t


def norm(w):
    return Fraction(factorial(sum(w) - 1), factorial(w[3]) * factorial(w[4]))


def native():
    checks = 0
    for w in product(range(2), range(2), range(2), range(7), range(7)):
        if not 1 <= sum(w) <= 6:
            continue
        for i, j in product(LABELS, repeat=2):
            # The signed commutator of lowering i and appending j.
            v, s = add(w, j)
            a, t = lower(v, i)
            if s:
                assert lower(v, j) == (w, int(s * norm(v) / norm(w)))
                assert s * norm(v) == lower(v, j)[1] * norm(w)
            u, c = lower(w, i)
            b, d = add(u, j)
            z, h = replace(w, i, j)
            sign = (-1) ** (odd(i) * odd(j))
            if h:
                assert replace(z, j, i)[0] == w
                assert h * norm(z) == replace(z, j, i)[1] * norm(w)
            data = Counter()
            data[a] += s * t
            data[b] -= sign * c * d
            data[z] -= sign * h
            data[w] -= sum(w) * (i == j)
            assert not any(data.values())
            checks += 1
    print("Divided-jet commutators and adjoints through degree six:", checks)


def permute(word, i, j):
    # Koszul sign of a transposition of positions, retaining ordinary order elsewhere.
    u = list(word)
    a = odd(u[i])
    b = odd(u[j])
    h = sum(odd(x) for x in u[i + 1 : j])
    u[i], u[j] = u[j], u[i]
    return tuple(u), (-1) ** (a * b + h * (a + b))


def exchange():
    tests = 0
    # Old slots use the natural tensor action. The new slots are graded symmetric.
    for r in range(1, 4):
        for new in combinations_with_replacement(LABELS, r):
            if any(new.count(i) > 1 for i in range(3)):
                continue
            for old in product(LABELS, repeat=2):
                data = Counter()
                for h, j in enumerate(new):
                    # Commute the lowering across the remaining translations,
                    # take the matrix unit on the old tensor and replace slot h.
                    tail = sum(odd(x) for x in new[h + 1 :])
                    for loc, i in enumerate(old):
                        left = sum(odd(x) for x in old[:loc])
                        power = odd(i) * odd(j) + (odd(i) + odd(j)) * (tail + left)
                        target = (
                            new[:h]
                            + (i,)
                            + new[h + 1 :]
                            + old[:loc]
                            + (j,)
                            + old[loc + 1 :]
                        )
                        data[target] += (-1) ** power
                        w, s = permute(new + old, h, r + loc)
                        data[w] -= s
                assert not any(data.values())
                tests += 1
    print("Old/new exchange signs for two old slots and one to three new:", tests)


def run():
    native()
    exchange()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    run()
