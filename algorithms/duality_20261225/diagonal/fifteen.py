"""The discriminant and transport of the surviving level-38 multiplet."""

from itertools import combinations_with_replacement, product
from flint import fmpz_mat
from origin import rotation, missing, odd_basis
from products import pmul, combine, weight, state, table


def lists():
    for n in range(1, 9):
        for w in combinations_with_replacement(range(2, 8), n):
            if sum(not i & 1 for i in w) != 2:
                continue
            if any(sum(bool(i & j) for i in w) != 5 for j in (2, 4)):
                continue
            if any(w.count(i) > 2 for i in (3, 5, 6)):
                continue
            yield tuple((i & 1, i >> 1 & 1, i >> 2, 0, 0) for i in w)


def diagonal():
    W = list(lists())
    assert len(W) == 12
    for Y in (17, 23):
        assert all(Y - len(w) >= len(w) - 2 for w in W)
        tests = [missing(w, Y, recheck=True) for w in W]
        assert sum(t[0] for t in tests) == 0
        assert sum(t[1] for t in tests) == 200
        assert all(rotation(w, Y) == t[:2] for w, t in zip(W, tests, strict=True))
        print(
            "Preceding length, lists, rows, cyclic columns, rank",
            Y,
            len(W),
            200,
            sum(t[2] for t in tests),
            200,
        )


def small():
    # All possible powers in the seven central letters. At (5,5)
    # either there is no graviton or there is one of flavour one.
    for w in ((), (1,)):
        for mask in range(8):
            for v in product(range(2), repeat=6):
                rest = tuple(i for i, j in zip(range(2, 8), v, strict=True) if j)
                extra = 5 - 2 * len(w) - len(rest)
                u = ((1,) * extra + rest, w, mask)
                if weight(u) == (5, 1, 1, 5):
                    yield u


def dressed(z):
    # L3 L2 of Tr x1^3 as a multiplication operator. In these
    # expressions the inputs to pmul are quadratic or cubic traces.
    def t(i, z):
        return pmul((i,), z)

    def a(z):
        return pmul((1, 1, 1), z)

    def first(z):
        return combine(t(2, a(z)), a(t(2, z)), -1)

    return combine(t(4, first(z)), first(t(4, z)), 1)


def cube(z):
    for _ in range(3):
        z = dressed(z)
    return z


def rank(T, basis):
    assert set().union(*T) <= set(basis)
    return fmpz_mat([[z.get(w, 0) for w in basis] for z in T]).rank()


def discriminant(z):
    def power(n, count):
        v = z
        for _ in range(count):
            v = pmul((1,) * n, v)
        return v

    return combine(power(2, 3), power(3, 2), -6)  # twice the discriminant


def transport():
    H = table(1)
    basis = list(small())
    big = [state(v) for v in odd_basis(8) if not v[0]]
    assert len(set(basis)) == len(basis) == 11
    proper = H((5, 1, 1, 5))
    earlier = H((14, 4, 4, 14))
    assert len(proper) == rank(proper, basis) == 9
    assert len(earlier) == rank(earlier, big) == 88
    full = [{u: 1} for u in basis]
    M = [discriminant(z) for z in full]
    assert all(not discriminant(z) for z in M)
    assert rank(M, set().union(*M)) == 1
    assert any(discriminant(z) for z in proper)
    print("Discriminant ranks, full block and proper subspace", 1, 1, "square", 0)
    missing_line = dressed({((1, 1), (), 0): 1})
    assert rank(proper + [missing_line], basis) == 10
    t = [
        rank(earlier + add, big)
        for add in (
            [],
            [cube(z) for z in proper],
            [cube(missing_line)],
            [cube(z) for z in full],
        )
    ]
    assert t == [88, 88, 89, 90]
    print("Small block, products, rank with excluded value", 11, 9, 10)
    print("Large threshold ranks alone, with proper, with excluded, with full", *t)
    H.cache_clear()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    diagonal()
    transport()
