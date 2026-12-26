"""Independent product ranks from generators of six finite matrix groups."""

from collections import Counter
from functools import cache
from flint import fmpz, nmod_mat
from counts import result
from groups import eigen
from ranks import triples, gradient, multiply

P = 1000081
UNIT = 111009
SQRT2 = 346769
SQRT5 = 183365


def generators(g):
    s = g[0]
    binary = s.startswith("2")
    s = s[-1]
    m = pow(2, -1, P)
    h = (1 + SQRT5) * m % P
    q = [(0, 1, 0, 0), (m, m, m, m)]
    if s == "O":
        q.append((SQRT2 * m, SQRT2 * m, 0, 0))
    if s == "I":
        q.append((0, m, h * m, (h - 1) * m))
    for a, b, c, d in q:
        assert (a * a + b * b + c * c + d * d) % P == 1
        if binary:
            u = [
                (a + UNIT * b, c + UNIT * d, 0),
                (-c + UNIT * d, a - UNIT * b, 0),
                (0, 0, 1),
            ]
        else:
            u = [
                (1 - 2 * (c * c + d * d), 2 * (b * c - d * a), 2 * (b * d + c * a)),
                (2 * (b * c + d * a), 1 - 2 * (b * b + d * d), 2 * (c * d - b * a)),
                (2 * (b * d - c * a), 2 * (c * d + b * a), 1 - 2 * (b * b + c * c)),
            ]
        u = tuple(tuple(z % P for z in row) for row in u)
        assert nmod_mat(list(map(list, u)), P).det() == 1
        yield u


def order(gen):
    seen = set()
    work = list(gen)
    while work:
        a = work.pop()
        if a in seen:
            continue
        seen.add(a)
        assert len(seen) <= 120
        for b in gen:
            work.append(
                tuple(
                    tuple(
                        sum(x * y for x, y in zip(row, col, strict=True)) % P
                        for col in zip(*b)
                    )
                    for row in a
                )
            )
    return len(seen)


@cache
def image(matrix, key):
    if key == (0, 0, 0, -1):
        return {key: 1}
    *w, slot = key
    if slot >= 0:
        u = tuple(w) + (-1,)
        return {
            k[:3] + (j,): v * matrix[j][slot] % P
            for k, v in image(matrix, u).items()
            for j in range(3)
            if matrix[j][slot]
        }
    i = next(j for j, x in enumerate(w) if x)
    w[i] -= 1
    z = Counter()
    for (a, b, c, _), v in image(matrix, tuple(w) + (-1,)).items():
        for j in range(3):
            if matrix[j][i]:
                z[a + (j == 0), b + (j == 1), c + (j == 2), -1] += v * matrix[j][i]
    return {k: x % P for k, x in z.items() if x % P}


def fixed(gen, keys):
    columns = []
    idx = {k: i for i, k in enumerate(keys)}
    for k in keys:
        col = []
        for matrix in gen:
            row = [0] * len(keys)
            for u, v in image(matrix, k).items():
                row[idx[u]] = v
            row[idx[k]] -= 1
            col.extend(row)
        columns.append(col)
    a = nmod_mat(columns, P).transpose()
    kernel, n = a.nullspace()
    for j in range(n):
        yield {k: int(kernel[i, j]) for i, k in enumerate(keys) if kernel[i, j]}


@cache
def basis(g, d, vector):
    if vector and d == 2:
        return [gradient(p) for p in basis(g, 3, False)]
    gen = list(generators(g))
    blocks = {}
    slots = range(3) if vector else [-1]
    for t in triples(d):
        for i in slots:
            n = t[2] + int(i == 2) if g[0].startswith("2") else 0
            blocks.setdefault(n, []).append(t + (i,))
    v = [p for keys in blocks.values() for p in fixed(gen, keys)]
    expected = sum(
        eigen(g, i - j + w)
        for i, j, k in triples(d)
        for w in ((1, -1, 0) if vector else (0,))
    )
    assert len(v) == expected, (g, d, vector, len(v), expected)
    return v


def rank_mod(columns):
    piv = {}
    for v in columns:
        v = {k: c % P for k, c in v.items() if c % P}
        while v:
            k = min(v)
            a = v.pop(k)
            if k not in piv:
                inv = pow(a, -1, P)
                piv[k] = {w: c * inv % P for w, c in v.items()}
                break
            for w, c in piv[k].items():
                t = (v.get(w, 0) - a * c) % P
                if t:
                    v[w] = t
                else:
                    v.pop(w, None)
    return len(piv)


def verify(g, limit):
    size = order(list(generators(g)))
    assert size == {"T": 12, "O": 24, "I": 60}[g[0][-1]] * (
        1 + int(g[0].startswith("2"))
    )
    total = fixed_count = 0
    ranks = []
    for d in range(2, limit + 1, 2):
        ambient = basis(g, d, True)
        products = [
            multiply(a, v)
            for r in range(2, d, 2)
            for a in basis(g, r, False)
            for v in basis(g, d - r, True)
        ]
        if d > 2:
            assert rank_mod(ambient + products) == len(ambient)
        r = rank_mod(products)
        total += r
        fixed_count += len(ambient)
        ranks.append(len(ambient) - r)
        assert len(ambient) - r == result(g)[d], (g, d, len(ambient), r)
    assert max(result(g)) <= limit
    print(g[0], size, limit, fixed_count, total, ranks)
    image.cache_clear()
    basis.cache_clear()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    assert fmpz(P).is_prime()
    assert [pow(x, 2, P) for x in (UNIT, SQRT2, SQRT5)] == [P - 1, 2, 5]
    print(
        "Prime",
        P,
        "group order, last degree, fixed and product totals, generators at each even degree",
    )
    for family in ("T", "O", "I", "2T", "2O", "2I"):
        verify(
            (family, 0),
            {"T": 10, "O": 12, "I": 18, "2T": 16, "2O": 22, "2I": 34}[family],
        )
