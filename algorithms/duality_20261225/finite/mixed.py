"""Product ranks on invariant factors. All changes of basis are rational."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement as multisets, permutations, product
from groups import GROUPS, tag, fixed


def basis(k):
    return list(multisets(range(3), k))


def rank(columns):
    pivot = {}
    for v in columns:
        a = Counter({i: F(x) for i, x in v.items() if x})
        while a:
            i = min(a)
            z = a[i]
            if i not in pivot:
                pivot[i] = {j: w / z for j, w in a.items()}
                break
            for j, w in pivot[i].items():
                a[j] -= z * w
                if not a[j]:
                    del a[j]
    return len(pivot)


def line(*terms):
    ans = Counter()
    for z, indices in terms:
        ans[tuple(sorted(indices))] += z
    return ans


def invariant(g, k):
    s, n = g
    if s in ("C", "D", "2D"):
        # Eigenbasis of the cyclic rotations, with an extra flip for D.
        for w in basis(k):
            modulus = n * (2 if s == "2D" else 1)
            if (w.count(0) - w.count(1)) % modulus:
                continue
            if s == "C":
                yield line((1, w))
                continue
            v = tuple(sorted((1, 0, 2)[i] for i in w))
            sign = (-1) ** w.count(1 if s == "2D" else 2)
            if w < v or (w == v and sign == 1):
                yield line((1, w), (sign, v))
    elif s.startswith("2"):
        assert n == 0
        yield line((1, (2,) * k))
    elif k == 2:
        yield line(*((1, (i, i)) for i in range(3)))
    elif s == "T":
        yield line((1, (0, 1, 2)))


def column(p, q):
    # Three times the polarization v^3 tensor q -> v tensor v^2 q.
    u = Counter()
    for a, x in p.items():
        for b, y in q.items():
            for i, j in enumerate(a):
                u[j, tuple(sorted(a[:i] + a[i + 1 :] + b))] += x * y
    return u


def rows(g):
    low = list(invariant(g, 3))
    quad = list(invariant(g, 2))
    assert rank(low) == len(low) == fixed(g, 3, 0)
    assert rank(quad) == len(quad) == fixed(g, 2, 0)
    h = rank([column(p, q) for p, q in product(low, quad)])
    k = fixed(g, 1, 2)
    u = fixed(g, 5, 0)
    v = fixed(g, 3, 1)
    assert h <= min(u + v, len(low) * len(quad))
    return len(low), len(quad), k, u, v, h, u + v - h


def octahedral():
    # Orbit of a mixed product under all determinant-one signed permutations.
    def act(t, p, s):
        return tuple(sorted(p[i] for i in t)), (-1) ** sum(s[i] for i in t)

    def take(x, p, s):
        out = Counter()
        for (a, b), z in x.items():
            v, u = act(a, p, s)
            w, t = act(b, p, s)
            out[v, w] += z * u * t
        return out

    it = []
    for p in permutations(range(3)):
        parity = sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])
        for s in product((0, 1), repeat=3):
            if (sum(s) + parity) % 2 == 0:
                it.append((p, s))
    assert len(it) == 24
    v = Counter()
    w = Counter()
    for i, j, k in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        v[tuple(sorted((i, j, j))), tuple(sorted((j, k)))] += 1
        v[tuple(sorted((i, k, k))), tuple(sorted((j, k)))] -= 1
        w[i, tuple(sorted((j, j, j, k)))] += 1
        w[i, tuple(sorted((k, k, k, j)))] -= 1
    assert all(v == take(v, p, s) for p, s in it)

    def image(z):
        d = Counter()
        for (a, b), x in z.items():
            q = column(line((x, a)), line((1, b)))
            d.update(q)
        return d

    assert image(v) == w and any(w.values())
    reps = []
    images = []
    for a, b in product(basis(3), basis(2)):
        z = Counter()
        for p, s in it:
            z.update(take({(a, b): 1}, p, s))
        reps.append(z)
        images.append(image(z))
    data = rank(reps), rank(images), rank(images + [w])
    assert data == (fixed(("O", 0), 1, 2) + 1, 1, 1)
    print("octahedral orbit sums", data)
    for k, x in sorted(w.items()):
        print(k, x)


if __name__ == "__main__":
    print("group primitive quadratic kernel symmetric hook invariant-products extra")
    for g in GROUPS:
        print(tag(g), *rows(g))
    octahedral()
