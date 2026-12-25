"""An explicit change of rank extension under the restored-current deformation."""

from fractions import Fraction
from itertools import product
from birth import substitute, cyclic
from couplings import add
from covariant import leading, correction
from fermat import scaled
from leigh import multiply, space
from operators import column, curl, odd, cayley
from pencil import apply, split_at, triangle_at, diagonal
from traces18 import rank, integral


def primitive(x, y, b):
    # Tr y ({[b,x],x^2} - Tr(x^2)[b,x]/2)
    return column(
        (1, y + b + x + x + x),
        (-1, y + x + b + x + x),
        (1, y + x + x + b + x),
        (-1, y + x + x + x + b),
        (-Fraction(1, 2), x + x + " " + y + b + x),
        (Fraction(1, 2), x + x + " " + y + x + b),
    )


def bridge():
    k = add(primitive("X", "Y", "B"), 1, primitive("Y", "X", "A"))
    current = column((1, "XA"), (-1, "YB"))
    scalar = odd(column((1, "XYZ")))
    r = multiply(current, scalar)
    s = odd(curl(column((-1, "X-YZL+"))))
    s = add(s, -1, substitute(s, (0, 2, 1)))
    s = add(s, -1, substitute(s, (1, 2, 0)))
    u = add(leading("Y", "Z", "X"), -1, leading("Z", "X", "Y"))
    v = add(correction("Y", "Z", "X"), -1, correction("Z", "X", "Y"))
    p = add(cayley("Y", "Z", "X"), -1, cayley("Z", "X", "Y"))
    t = multiply(column((1, "XXX"), (-1, "YYY")), scalar)
    return k, current, r, s, u, v, p, t


def test_words():
    k, current, r, s, u, v, p, t = bridge()
    assert odd(k) == scaled(2, k)
    for h in (0, 1, -2):
        assert apply(current, split_at, h) == column((h, "XXX"), (-h, "YYY"))
        assert not apply(current, triangle_at, h)
        assert apply(k, split_at, h) == add(p.copy(), Fraction(1, 3), t)
        assert not apply(k, triangle_at, h)
        assert apply(u, split_at, h) == scaled(3 * h, p)
        assert apply(r, split_at, h) == scaled(h, t)
        for a, b in ((u, v), (r, s)):
            assert not add(apply(a, triangle_at, h), 1, apply(b, split_at, h))
            assert not apply(b, triangle_at, h)
        a = add(add(u.copy(), 1, r), -3 * h, k)
        b = add(v.copy(), 1, s)
        assert not apply(a, split_at, h)
        assert not add(apply(a, triangle_at, h), 1, apply(b, split_at, h))
        assert not apply(b, triangle_at, h)
    assert rank([integral(p), integral(t)]) == 2
    print(
        "Current, partner and universal combination checked as polynomial identities in h."
    )


def independence():
    """The two cyclic copies of each column stay independent for every finite h."""

    def project(z):
        return add(odd(z), -1, cyclic(odd(z))[1])

    cols = []
    for w in space((6, 0, 0, 0), 4):
        x = project(split_at(w, 0))
        y = project(split_at(w, 1))
        if x or y:
            cols.append([x, add(y, -1, x)])

    def size():
        diag = diagonal(cols)
        assert all(not d.degree() for d in diag)
        return len(diag)

    ranks = [size()]
    k, current, r, s, u, v, p, t = bridge()
    for x, y in ((u, {}), (r, scaled(-3, k))):
        pairs = zip(cyclic(project(x)), cyclic(project(y)), strict=True)
        cols.extend(list(q) for q in list(pairs)[:2])
        ranks.append(size())
    assert ranks == [18, 20, 22]
    print("Undotted ranks for every finite h, incoming, adding U, adding V-3hK", ranks)


def scalar_test():
    # Use integers throughout. Store Y/i in the first Pauli block and restore
    # the phase analytically from the number of Y letters.
    zeros = [0] * 5
    x = [
        [0, 1, 0, 0, 0],
        [1, 0, 0, 0, 0],
        [0, 0, 1, 0, 0],
        [0, 0, 0, 1, 0],
        [0, 0, 0, 0, -2],
    ]
    y = [[0, -1, 0, 0, 0], [1, 0, 0, 0, 0], zeros, zeros, zeros]
    z = [[1, 0, 0, 0, 0], [0, -1, 0, 0, 0], zeros, zeros, zeros]
    mats = [x, y, z]

    def mul(a, b):
        return [
            [
                sum(c * d for c, d in zip(row, col, strict=True))
                for col in zip(*b, strict=True)
            ]
            for row in a
        ]

    def trace(a):
        return sum(row[j] for j, row in enumerate(a))

    def evaluate(v):
        out = 0
        for word, c in v.items():
            val = 1
            for tr in word:
                g = mats[tr[0][0]]
                for j, p, m in tr[1:]:
                    assert p == m == 0
                    g = mul(g, mats[j])
                val *= trace(g)
            count = sum(j == 1 for tr in word for j, p, m in tr)
            if val:
                assert count % 2
                out += (-1) ** ((count - 1) // 2) * val * c
        return out

    for i, j in product(range(3), repeat=2):
        a, b = mats[i], mats[j]
        assert trace(a) == 0
        assert all(
            a[k][j2] == (-1 if i == 1 else 1) * a[j2][k]
            for k, j2 in product(range(5), repeat=2)
        )
        if i != j:
            assert mul(a, b) == [[-t for t in r] for r in mul(b, a)]
    p, t = bridge()[-2:]
    assert (evaluate(p), evaluate(t)) == (8, -24)
    print(
        "Five-colour scalar test in units of i before trace weights",
        evaluate(p),
        evaluate(t),
    )


def run():
    test_words()
    independence()
    scalar_test()


if __name__ == "__main__":
    run()
