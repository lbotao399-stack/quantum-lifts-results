"""Twelve primitive undotted directions at six colours. See SIX.md."""

from fractions import Fraction
from functools import cache

from couplings import add
from lower22 import extra_product
from third22 import Window, change, gain, pairs, parameter, total
from traces18 import eliminate, integral, rank
from words22 import clear, count, project_column, relations


@cache
def identity_basis(n, sign, p):
    """Impose identities in the unweighted coordinates, then change bases."""
    length = 9 if not p else 10 - p
    expected = count(length, p, 10, sign) - count(length, p, n, sign)
    if not expected:
        return []
    pivots = {}
    cols = []
    for col in relations(p, length, n, sign):
        v = integral(weight(col, n))
        if eliminate(pivots, v) is None:
            cols.append(v)
        if len(cols) == expected:
            break
    assert len(cols) == expected
    clear()
    return cols


def weight(v, n):
    # The common power depending only on the row is irrelevant to column ranks.
    return {w: c * Fraction(n, 4) ** len(w) for w, c in v.items()}


def normal_forms(pivots):
    """Reduce all coordinate vectors once, in reverse pivot order."""
    basis = {}
    for i, (_, z, _) in reversed(pivots.items()):
        v = {}
        for j, c in z.items():
            if j != i:
                add(v, -c, basis.get(j, {j: 1}))
        basis[i] = {j: Fraction(c, z[i]) for j, c in v.items()}
    return basis


def test(w, n, product):
    sign = w.sign
    t = parameter(n)
    pos = {v: j for j, (v, *_) in enumerate(w.matrix[0])}
    tail = w.interval(1, 2, t)
    basis = normal_forms(tail)

    def reduce_column(z):
        v = {}
        for k, x in z.items():
            add(v, x, basis.get(k, {k: 1}))
        return v

    def image(op):
        z = {}
        for v, k in op.items():
            _, r, x, b = w.matrix[0][pos[v]]
            add(z, k, r | change(x, b, t))
        return reduce_column(z)

    def source(col):
        return image(weight(project_column(col, 0, sign), n))

    # Use actual unweighted trace products, including the relative weight of the
    # fourth source which contains one trace fewer than the other three.
    cols = [source(v) for v, z in pairs(0)]
    assert rank([integral(z) for z in cols]) == 4
    piv = {}
    for p in (2, 1):
        for y in identity_basis(n, sign, p):
            eliminate(piv, integral(reduce_column(w.index(p, y))))
        if p == 2:
            assert gain(piv, cols) == 4
    if n >= 7:
        assert gain(piv, cols) == 4
        print(
            "Colour",
            n,
            "exchange",
            sign,
            "second rank on the four sources",
            4,
            flush=True,
        )
        return

    assert len(piv) == (192 if sign == 1 else 195)
    good = [cols[1], total(cols, [2, 0, -3, 3])]
    assert gain(piv, cols) == 2 and not gain(piv, good)
    assert all(gain(piv, [cols[i]]) for i in (0, 2, 3))

    # An alternative leading ancestor may use *any* input identity.
    ext = {}
    for z in identity_basis(n, sign, 0):
        eliminate(ext, integral(image(z)))
    assert len(ext) == (221 if sign == 1 else 209)
    assert gain(ext, cols) == 4
    eliminate(ext, integral(source(product)))
    assert gain(ext, cols) == 4 and gain(ext, good) == 2
    print(
        "Colour 6 exchange",
        sign,
        "tail, finite relations, alternatives with products, primitive",
        len(tail),
        len(piv),
        len(ext),
        gain(ext, good),
        flush=True,
    )
    if sign == 1:
        assert count(8, 3, 6) == count(8, 3, 10)
        # Every last-row singlet has already paired. The third differential
        # cannot remove either of the two classes found through the second row.
        last = w.interval(1, 3, t)
        basis = normal_forms(last)
        fin = {}
        for p in (2, 1):
            for z in identity_basis(n, sign, p):
                eliminate(fin, integral(reduce_column(w.index(p, z))))
        assert not gain(fin, [reduce_column(x) for x in w.goals])
        all_rows = [source(v) for v, z in pairs(0)]
        assert len(last) + len(fin) == 10994
        assert gain(fin, all_rows) == 2
        assert not gain(fin, [all_rows[1], total(all_rows, [2, 0, -3, 3])])
        print(
            "Last singlets remaining at six colours",
            0,
            "full test rank",
            10994,
            flush=True,
        )
    else:
        assert count(7, 3, 6, sign) == 0


def derivative(w, n):
    """Exclude a new finite preimage of the total derivative, including undotted inputs."""
    assert w.sign == 1 and n in (7, 8)
    pivots = w.interval(0, 3, parameter(n))
    assert len(pivots) == 15576
    basis = normal_forms(pivots)

    def reduce_column(z):
        v = {}
        for k, c in z.items():
            add(v, c, basis.get(k, {k: 1}))
        return v

    full = {}
    sizes = []
    for p in (1, 0):
        length = 10 - p
        expected = count(length, p, 10) - count(length, p, n)
        d = {}
        for z in relations(p, length, n):
            col = integral(w.index(p, weight(z, n)))
            if eliminate(d, col) is None:
                eliminate(full, integral(reduce_column(col)))
            if len(d) == expected:
                break
        assert len(d) == expected
        sizes.append((len(d), len(full)))
        clear()
    assert sizes == {8: [(7, 7), (16, 19)], 7: [(53, 31), (83, 68)]}[n]
    assert gain(full, [reduce_column(w.translation)]) == 1
    assert not gain(full, [reduce_column(w.third), reduce_column(w.ph)])
    print(
        "Colour",
        n,
        "finite identities and gains",
        sizes,
        "remaining derivative",
        1,
        flush=True,
    )


def check(w, product):
    for n in (8, 7, 6):
        test(w, n, product)
        identity_basis.cache_clear()
        if n > 6 and w.sign == 1:
            derivative(w, n)


def main():
    product = extra_product()
    for sign in (1, -1):
        w = Window(sign)
        if sign == -1:
            w.first()
            w.second()
        check(w, product)
        del w
    print("Two independent directions per sign and phase, total", 2 * 2 * 3)


if __name__ == "__main__":
    main()
