"""Insertion along an explicit conjugation from diagonal to companion form."""

import components as c
from fractions import Fraction as F
from collections import Counter
from itertools import permutations


def primary():
    x = c.multiply({w: 2 * t for w, t in c.traces((7, 7)).items()}, c.threshold())
    P = [
        (w, c.sign(sum(i > j for k, i in enumerate(w) for j in w[k + 1 :])))
        for w in permutations(range(3))
    ]
    ferm = (6, -5, 3)
    comb = Counter(x)
    for (i, j, k), a in P:
        for (left, m, n), b in P:
            for u in range(3):
                z = c.traces(
                    (7, ferm[left]),
                    (1 << u, ferm[i]),
                    (ferm[m], ferm[j]),
                    (ferm[u], ferm[n], ferm[k]),
                )
                for key, val in z.items():
                    comb[key] += 32 * a * b * val
            for (u, v, w), d in P:
                z = c.traces(
                    (ferm[u], ferm[left], ferm[i]),
                    (ferm[v], ferm[m], ferm[j]),
                    (ferm[w], ferm[n], ferm[k]),
                )
                for key, val in z.items():
                    comb[key] -= F(8, 9) * a * b * d * val
    ans = {k: int(v) for k, v in comb.items() if v}
    assert all(ans.get(k, 0) == v for k, v in comb.items())
    assert not c.derive(ans, c.split)
    return ans


def grav(i):
    j = 2 * i if i < 4 else 1
    k = 2 * j if j < 4 else 1
    return c.derive(
        c.derive({(i, i): 1, (i + 64, i + 128): 1}, c.translate, j), c.translate, k
    )


# At s0=1 use 0,2,4,6 for g, 3,5,7 for s and 9 for the even path parameter u.
def add(*L):
    r = Counter()
    for z in L:
        r.update(z)
    return c.clean(r)


def scl(z, k):
    return {w: t * k for w, t in z.items() if t * k}


def mul(*L):
    r = {(): 1}
    for z in L:
        r = c.multiply(r, z)
    return r


s1, s2, s3 = [{(i,): 1} for i in (3, 5, 7)]
B = {2: s1, 4: s2, 6: scl(add(s3, mul(s1, s2)), -1)}


def subst():
    T = {}
    for off, sgn in [(64, -1), (128, 1)]:
        r = {(): F(1, 2), (9,): F(sgn, 2)}
        d = mul(r, add(r, {(): -1}))
        f = [{(): 1}, mul(r, s1), mul(r, s2), add(mul(r, s3), scl(mul(d, s1, s2), -1))]
        for j in (0, 2, 4, 6):
            T[off + j + 1] = f[j // 2]
            T[off + j] = add(
                *(
                    scl(
                        mul({(k,): 1}, f[(j - k) // 2]),
                        c.sign(c.odd(k) * (j - k).bit_count()) * c.exterior(k, j - k),
                    )
                    for k in (0, 2, 4, 6)
                    if not k & ~j
                )
            )
    return T


T = subst()


def ev(z):
    out = Counter()
    for w, t in z.items():
        if w[0] not in B or w[1] < 64:
            continue
        x = mul(B[w[0]], *(T[a] for a in w[1:]))
        for k, v in x.items():
            out[k] += v * t
    return c.clean(out)


def integ(z):
    out = Counter()
    for w, a in z.items():
        n = w.count(9)
        out[w[: len(w) - n]] += F(a, n + 1)
    return c.clean(out)


def verify():
    base = c.threshold()
    dressed = primary()
    w = grav(1)
    assert not c.derive(w, c.split)
    assert c.roots(w, 0) == {(1, 7): 2, (3, 5): -2}
    z = c.multiply(dressed, c.multiply(w, w))
    # Insertion in the relative letters only. The matrices have no diagonal
    # components along the path, so exactly one h component is required.
    assert (len(base), len(dressed), len(z)) == (117, 289, 1846)
    for v, degree, second in ((base, 2, False), (dressed, 4, True), (z, 6, True)):
        word = (0, 3, 5, 6) + (7,) * degree
        a = ev(v)
        expected = {word + (9,): -320}
        if second:
            expected[word + (9, 9, 9)] = 320
        assert a == expected
        b = integ(a)
        assert b == {word: -80 if second else -160}
        print("Degree, terms, integrated coefficient at s0=1", degree, len(v), b[word])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    verify()
