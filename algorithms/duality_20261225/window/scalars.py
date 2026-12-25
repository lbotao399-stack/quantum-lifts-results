"""Injective plane assignments in the scalar relations and the first images."""

from collections import Counter
from functools import cache
from itertools import product
from random import Random

from charges import all_types, code, previous

# A byte contains 1 << i for a singleton polarized by ordinary label i.
# One bytes object is a whole one-plane factor. The factors in an assignment
# are labelled, even when two of the words agree.


def flat(weight):
    return bytes(1 << i for i, m in enumerate(weight) for _ in range(m))


def subsets(w, degree):
    for u in product(*(range(min(degree, i) + 1) for i in w[1:])):
        n = degree - sum(u)
        if 0 <= n <= w[0]:
            yield (n,) + u


def minus(w, v):
    return tuple(a - b for a, b in zip(w, v, strict=True))


def strips(t, k):
    for u in product(*(range(a, b + 1) for a, b in zip(t[1:] + (0,), t))):
        if sum(t) - sum(u) == k:
            yield tuple(i for i in u if i)


def even(t):
    return int(all(not x % 2 for x in t))


def dimension(t, r):
    """Pieri for pair powers, one quartic, one sextic or two quartics."""
    excess = sum(t) - 2 * r
    x = even(t)
    if excess >= 4:
        x += sum(even(a) for a in strips(t, 4))
    if excess >= 6:
        x += sum(even(a) for a in strips(t, 6))
        # Sym^2(Sym^4) = [8]+[6,2]+[4,4], using two-row Jacobi-Trudi.
        for i in range(0, 5, 2):
            x += sum(even(a) for b in strips(t, 8 - i) for a in strips(b, i))
            if i:
                x -= sum(even(a) for b in strips(t, 9 - i) for a in strips(b, i - 1))
    assert x >= 0
    return x


@cache
def words(w, profile):
    if not profile:
        return () if any(w) else ((),)
    out = []
    for v in subsets(w, profile[0]):
        a = flat(v)
        for rest in words(minus(w, v), profile[1:]):
            if not rest or a <= rest[0] or profile[0] != profile[1]:
                out.append((a,) + rest)
    return tuple(out)


def high(t, r):
    for n in range(r + 1, sum(t) // 2 + 1):
        k = sum(t) - 2 * n
        yield from words(t, (k + 2,) + (2,) * (n - 1))
        if k == 4:
            yield from words(t, (4, 4) + (2,) * (n - 2))


def order(xs):
    return tuple(sorted(xs))


def lowerings(t, r):
    for i in range(len(t) - 1):
        u = list(t)
        u[i] += 1
        u[i + 1] -= 1
        for xs in high(tuple(u), r):
            out = Counter()
            for j, x in enumerate(xs):
                if n := x.count(1 << i):
                    v = bytes(sorted(x.replace(bytes([1 << i]), bytes([2 << i]), 1)))
                    out[order(xs[:j] + (v,) + xs[j + 1 :])] += n
            yield out


def multiply(t, k, r):
    # Extend an injective assignment by a fresh plane or by one existing plane.
    for v in subsets(t, k):
        x = flat(v)
        for xs in high(minus(t, v), r):
            out = Counter({order(xs + (x,)): 1})
            for i, b in enumerate(xs):
                out[order(xs[:i] + (bytes(sorted(b + x)),) + xs[i + 1 :])] += 1
            yield out


def marks(w, cost):
    if not cost:
        yield (), w
        return
    for k in (2, 4):
        if k - 1 > cost:
            continue
        for v in subsets(w, k):
            x = flat(v)
            for seq, u in marks(minus(w, v), cost - k + 1):
                if not seq or (len(x), x) <= (len(seq[0]), seq[0]):
                    yield (x,) + seq, u


def assignments(xs):
    if not xs:
        yield (), 1
        return
    for x, b in assignments(xs[1:]):
        yield (xs[0],) + x, b * 2
    for j in range(1, len(xs)):
        for x, b in assignments(xs[1:j] + xs[j + 1 :]):
            yield (bytes(sorted(xs[0] + xs[j])),) + x, b * 2


def gram(t, seed, p):
    rand = Random(seed)
    U = {1 << i: [rand.randint(1, 10000) for _ in range(3)] for i in range(len(t))}
    G = {
        bytes([i, j]): (2 if i != j else 1) * sum(a * b for a, b in zip(U[i], U[j])) % p
        for i in U
        for j in U
        if i <= j
    }

    @cache
    def coefficient(u):
        if not u:
            return 1
        return coefficient(u[1:]) * G[u[0]] * pow(u.count(u[0]), -1, p) % p

    return coefficient


def pfaffians(t, r, c, p):
    # On each plane the pencil has constant 1 and positive terms A+2H+H^2.
    for cost in range(sum(t) - 2 * r - 1):
        for seed in range(4):
            f = gram(t, seed + 4 * c, p)
            for xs, u in marks(t, cost):
                z = Counter()
                for q, b in assignments(xs):
                    for a in words(u, (2,) * (sum(u) // 2)):
                        z[order(q + a)] += b * f(a)
                yield cost, z
            f.cache_clear()


class Rank:
    def __init__(self, cols, p, reverse):
        self.idx = {v: i for i, v in enumerate(cols)}
        self.p = p
        self.pivots = {}
        self.choose = max if reverse else min

    def add(self, z):
        p = self.p
        v = {self.idx[k]: x % p for k, x in z.items() if x % p}
        while v:
            j = self.choose(v)
            m = v[j]
            if j not in self.pivots:
                a = pow(m, -1, p)
                self.pivots[j] = {k: a * x % p for k, x in v.items()}
                return
            for k, x in self.pivots[j].items():
                if n := (v.get(k, 0) - m * x) % p:
                    v[k] = n
                else:
                    v.pop(k, None)

    def remaining(self):
        return len(self.idx) - len(self.pivots)


def test(t, r, p, reverse):
    cols = list(map(order, high(t, r)))
    q = Rank(cols, p, reverse)
    assert len(q.idx) == len(cols)
    for z in lowerings(t, r):
        q.add(z)
    d = q.remaining()
    assert d == dimension(t, r)
    for k in range(2, sum(t) - 2 * r, 2):
        for z in multiply(t, k, r):
            q.add(z)
    rest = q.remaining()
    cost = -1
    if rest:
        for cost, z in pfaffians(t, r, int(reverse), p):
            q.add(z)
            if not q.remaining():
                break
    assert not q.remaining(), (r, t, p, q.remaining())
    return len(cols), d, rest, cost


def diagrams(r, s):
    return {
        t: d for t in all_types(r, s) if sum(t[3:]) <= 2 * s and (d := dimension(t, r))
    }


def main():
    for r in range(5, 11):
        for s in (3, 1):
            prior = diagrams(r - 1, s) if r > 5 else {}
            for t, d in sorted(diagrams(r, s).items(), reverse=True):
                if prior.get(previous(t)) == d:
                    continue
                assert r <= 9
                first = test(t, r, 1000003, False)
                second = test(t, r, 1000033, True)
                assert first[:3] == second[:3]
                print(r, code(t), *first, second[-1])
                words.cache_clear()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
