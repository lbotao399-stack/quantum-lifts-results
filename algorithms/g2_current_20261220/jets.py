"""Check the pair ambiguity directly on signed Taylor components over Q."""

from collections import Counter
from functools import cache
from itertools import permutations, product
from flint import fmpz_mat
from colour_test import e, L, pair, g

# (plus, minus, flavour mask).  The five-leg evaluations are chosen here
# with elements of both the long-root subalgebra and its complement.
short = [
    (12, 11, 2, 12, 1),
    (4, 9, 8, 7, 8),
    (2, 6, 9, 12, 0),
    (10, 9, 11, 12, 1),
    (12, 9, 10, 9, 8),
    (8, 2, 7, 11, 0),
]


def odd(t):
    return (t[2].bit_count() + 1) % 2


def div(t):
    p, q, a = t
    return [
        (i, j, b)
        for i in range(p + 1)
        for j in range(q + 1)
        for b in range(a + 1)
        if b & a == b and (i or j or b)
    ]


def words(t, n):
    if n == 1:
        return [(t,)] if any(t) else []
    return [
        (v,) + z
        for v in div(t)
        for z in words(tuple(i - j for i, j in zip(t, v)), n - 1)
        if v <= z[0]
    ]


def join(u, v):
    a, b = u[2], v[2]
    assert not a & b
    inv = sum((a >> (i + 1)).bit_count() for i in range(3) if b >> i & 1)
    sign = (-1) ** (a.bit_count() * odd(v) + inv)
    return tuple(i + j for i, j in zip(u, v)), sign


@cache
def two(x, y, u, v):
    return pair(L(x, u), L(y, v)), pair(L(x, v), L(y, u))


def project(out, u, v, x, y, h, j, sign):
    c, d = two(x, y, h, j)
    if v < u:
        u, v = v, u
        c, d = d, c
        sign *= (-1) ** (odd(u) * odd(v))
    if u == v:
        c += (-1) ** odd(u) * d
    out[u, v, 0] += sign * c
    if u != v:
        out[u, v, 1] += sign * d


def entry(w, test):
    out = Counter()
    x, y, a, b, c = [e[i] for i in test]
    inputs = [a, b, c]
    for i, j, k in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
        u, sign = join(w[i], w[j])
        sign *= (-1) ** (odd(w[k]) * sum(odd(w[z]) for z in (i, j) if z > k))
        project(out, u, w[k], x, y, L(inputs[i], inputs[j]), inputs[k], sign)
    return out


def independent_tests():
    # Select the first six independent trees, outside the 3 by 3 subalgebra.
    rows, cases = [], []
    for t in short:
        x, y, a, b, c = [e[i] for i in t]
        r = [pair(x, L(h, L(k, L(ell, y)))) for h, k, ell in permutations((a, b, c))]
        if fmpz_mat(rows + [r]).rank() > len(rows):
            rows.append(r)
            cases.append(t)
    assert len(rows) == 6
    print("second colour minor", fmpz_mat(rows).det())
    return cases


def check(t, tests):
    cols = [
        (u, v, k)
        for u, v in words(t, 2)
        if sum(u[:2]) and sum(v[:2])
        for k in range(1 + (u != v))
    ]
    table = [entry(w, c) for w in words(t, 3) for c in tests]
    m = fmpz_mat([[r[k] for k in cols] for r in table])
    rank = m.rank()
    assert len(cols) - rank == int(not t[2]), (t, cols, rank)
    if not t[2]:
        # The one remaining column is the split of the single full jet
        # coupled through the bracket of the two input colours.
        null = []
        for u, v, k in cols:
            _, s = join(u, v)
            null.append(s * (-1) ** k)
        assert not any(m * fmpz_mat(len(cols), 1, null))
    return len(cols), rank


def enumerate_pairs():
    jets = [
        (p, q, a)
        for p, q, a in product(range(4), range(4), range(8))
        if 1 <= p + q + a.bit_count() <= 3
    ]
    counts = Counter()
    for u, v in product(jets, repeat=2):
        i, j = [x + y + a.bit_count() for x, y, a in (u, v)]
        if i + j not in (3, 4, 5) or u[2] | v[2] != 7:
            continue
        counts[2 + sum(u[:2]) + sum(v[:2]), (u[2] & v[2]).bit_count()] += 1
    print("ordered active input inventory", dict(sorted(counts.items())))
    return sorted(counts)


def injection():
    # Q0 on the three divided two-dot letters into two ordinary gauginos.
    rows = []
    for i in range(28):
        for j in range(i + 1, 28):
            h, k = i // 14, j // 14
            rows.append(
                [
                    L(e[i % 14], e[j % 14])[r] if n == h + k else 0
                    for n in range(3)
                    for r in g
                ]
            )
    m = fmpz_mat(rows)
    assert m.rank() == 42
    # Row reduction on the two-jet tensor with arbitrary spectators is
    # injective already on one factor. Check also after exterior projection.
    reduced = [i for i in range(m.nrows()) if any(rows[i])]
    cols = [(i, j) for i in range(42) for j in range(i + 1, 42)]
    assert len(cols) == 861
    by_right = [[i for i, j in cols if j == k] for k in range(42)]
    rank = sum(
        fmpz_mat([[rows[h][i] for i in block] for h in reduced]).rank()
        for block in by_right
        if block
    )
    assert rank == 861
    print("two-dot split", m.nrows(), m.ncols(), m.rank(), "exterior minor", rank)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions")
    tests = independent_tests()
    for n, r in enumerate_pairs():
        if n + r <= 2:
            continue
        dims = [check((n - ell, ell, 2**r - 1), tests) for ell in range(n + 1)]
        print("dots", n, "flavours", r, "domain and rank by minus count", dims)
    injection()
