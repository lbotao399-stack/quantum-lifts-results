"""Explicit products on the three-colour threshold restrictions."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, product
import sys
from pathlib import Path
from flint import fmpz_mat, nmod_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "su3_collision_20261224"))
from counts import odd_basis  # noqa: E402

P = 1000003
BITS = (1, 2, 4)
# central, w with index bit, translated primary, leftmost L has lowest bit


def odd(x):
    return int(x.bit_count() == 2)


def sign(x):
    return -1 if x % 2 else 1


def ext(x, i):
    return sign((x // (2 * i)).bit_count())


@cache
def norm(c):
    v = [x for x in c if odd(x)]
    if len(v) != len(set(v)):
        return (), 0
    return tuple(sorted(c)), sign(sum(i > j for i, j in combinations(v, 2)))


def times(c, w, u, v=1):
    d, g, mask = u
    f, s = norm(c + d)
    if s:
        yield (f, tuple(sorted(g + w)), mask), s * v


def L(i, u):
    c, w, mask = u
    v = 1
    for j, t in enumerate(c):
        if not t & i:
            h, s = norm(c[:j] + (t + i,) + c[j + 1 :])
            if s:
                yield (h, w, mask), s * v * ext(t, i)
        if odd(t):
            v = -v
    if not mask & i:
        yield (c, w, mask + i), v * sign((mask & (i - 1)).bit_count())


def eps(i, j, k):
    return (
        sign(sum(a > b for a, b in combinations((i, j, k), 2))) if i | j | k == 7 else 0
    )


def S(i, j, u):
    # On L_a L_b O the two missing indices produce -L_b L_a tr(phi_i phi_j).
    c, w, mask = u
    for a, b in combinations([t for t in BITS if mask & t], 2):
        sg = sign((mask & (b - 2 * a)).bit_count())
        for k, r in ((i, j), (j, i)):
            if e := eps(k, a, b):
                yield from times((), (r,), (c, w, mask - a - b), -e * sg)


def apply(op, u):
    if len(op) == 1:
        yield from L(op[0], u)
    if len(op) == 2:
        yield from times(op, (), u, 6)
        yield from S(*op, u)
    if len(op) == 3:
        yield from times(op, (), u, -6)
        for j, t in enumerate(op):
            for v, a in S(*(op[:j] + op[j + 1 :]), u):
                yield from times((t,), (), v, a)


def pmul(op, Q):
    z = Counter()
    for u, a in Q.items():
        for v, b in apply(op, u):
            z[v] += a * b
    return {k: v for k, v in z.items() if v}


def weight(u):
    c, w, mask = u
    return tuple(
        sum(bool(t & i) for t in c) + len(w) + w.count(i) + int(bool(mask & i))
        for i in BITS
    ) + (len(c) + 2 * len(w),)


def pols(high):
    # Six permutations of the additional input
    out = defaultdict(list)
    if high == 1:
        for i in BITS:
            for j in BITS:
                if i != j:
                    a = (tuple(sorted((i, i, i, i + j))), (), 0)
                    out[weight(a)].append({a: 1})
    return out


def table(high):
    ops = [op for n in range(1, 4) for op in combinations_with_replacement(BITS, n)]
    E = pols(high)

    @cache
    def span(k):
        a, b, c, y = k
        # Restrict the search for products only. The final columns
        # are tested against the complete basis.
        if (
            min(k) < 0
            or y - a < -1
            or y - a > 1
            or a + b + c > 3 * y + 3
            or max(a, b, c) > y + 1
        ):
            return []
        X = []
        if a + b + c == y and y >= 3:
            X.append({((1,) * a + (2,) * b + (4,) * c, (), 0): 1})
        X.extend(E[k])
        for op in ops:
            n = len(op)
            prev = tuple(k[j] - op.count(i) for j, i in enumerate(BITS)) + (
                y - (n if n > 1 else 0),
            )
            for Q in span(prev):
                z = pmul(op, Q)
                if not z:
                    continue
                assert all(weight(v) == k for v in z)
                X.append(z)
        if not X:
            return []
        basis = sorted(set().union(*X))
        # Retain the original integer columns at modular pivot positions.
        M = nmod_mat([[u.get(w, 0) % P for u in X] for w in basis], P)
        m, r = M.rref()
        col = [next(i for i in range(len(X)) if int(m[j, i])) for j in range(r)]
        return [X[i] for i in col]

    return span


def state(v):
    m, w, tr, z = v
    assert not m
    return (
        tuple(sorted(t for i, t in zip(z, [1, 2, 4, 6, 3, 5, 7]) for _ in range(i))),
        tuple(t for t, n in zip(BITS, w) for i in range(n)),
        sum(t * j for t, j in zip(BITS, tr)),
    )


def combine(A, B, factor):
    out = Counter(A)
    for k, v in B.items():
        out[k] += factor * v
    return {k: v for k, v in out.items() if v}


def identities():
    # Verify translations, the double commutator with a simple scalar
    # pair, and the commutativity of those pairs before central factors.
    def scalar(i, j, z):
        out = Counter()
        for w, v in z.items():
            for k, a in S(i, j, w):
                out[k] += a * v
        return {k: v for k, v in out.items() if v}

    def trans(i, z):
        return pmul((i,), z)

    def first(i, j, a, z):
        return combine(trans(a, scalar(i, j, z)), scalar(i, j, trans(a, z)), -1)

    count = 0
    for mask in range(8):
        u = ((), (), mask)
        z = {u: 1}
        for i, j in combinations_with_replacement(BITS, 2):
            assert not combine(trans(i, trans(j, z)), trans(j, trans(i, z)), 1)
            for a, b in product(BITS, repeat=2):
                left = combine(
                    trans(b, first(i, j, a, z)), first(i, j, a, trans(b, z)), 1
                )
                right = Counter()
                for k, other in ((i, j), (j, i)):
                    right[((), (other,), mask)] += eps(k, a, b)
                assert not combine(left, right, -1)
                assert scalar(i, j, scalar(a, b, z)) == scalar(a, b, scalar(i, j, z))
                count += 1
    print("Double translations and commuting scalar actions", count)
    # L_1(t^n t_2 O) in the (central fermion, simple translate) basis.
    variation = fmpz_mat([[4, 0], [0, 8]])
    x = fmpz_mat([[-1], [1]])
    assert variation * x - 8 * x == fmpz_mat([[4], [0]])


def run():
    identities()
    for high in (0, 1):
        H = table(high)
        for k in (8, 9):
            basis = [state(v) for v in odd_basis(k) if not v[0]]
            key = (k + 6, 4, 4, k + 6)
            assert len(set(basis)) == len(basis) == 90 and all(
                weight(w) == key for w in basis
            )
            T = H(key)
            assert set().union(*T) <= set(basis)
            A = fmpz_mat([[v.get(w, 0) for w in basis] for v in T])
            r = A.rank()
            assert r == len(T) == (87 + 2 * (k - 8) + high)
            print(
                "Level, extra seed, threshold products, rational rank",
                52 + 2 * k,
                high,
                len(T),
                r,
            )
            if r == 90:
                x = A.det()
                assert x
                for p in (2, 3, 5, 7):
                    n = 0
                    while x % p == 0:
                        n += 1
                        x //= p
                    print("Determinant valuation", p, n)
                print("Signed remaining factor", x)
        H.cache_clear()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    run()
