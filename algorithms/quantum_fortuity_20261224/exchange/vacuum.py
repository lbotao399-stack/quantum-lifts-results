"""Exact residual gauge tests on two scalar backgrounds, including all flavour images."""

from fractions import Fraction
from itertools import permutations
from math import prod
from pathlib import Path

from birth import spin_zero
from couplings import add
from fermat import action, combination, loop, scaled, tree
from ordered18 import apply, opposite, stacked
from partners18 import flavour_sum, partners
from traces18 import WIDTH, echelon, integral, modulo, reverse, shift


def slot(word, sign):
    # X,Y,Z,F,L-,L+ only. Take eta before xi and average the scalar flavours.
    letters = [a for t in word for a in t]
    if (6, 0, 0) not in letters:
        return (0, 0)
    assert sorted(letters) == [
        (0, 0, 0),
        (1, 0, 0),
        (2, 0, 0),
        (6, 0, 0),
        (7, 0, 1),
        (7, 1, 0),
    ]
    order = 1 if [p for i, p, m in letters if i == 7] == [0, 1] else -1
    co = {-2: 0, 0: 0, 2: 0}
    for g in permutations(range(3)):
        parity = sum(i > j for k, i in enumerate(g) for j in g[k + 1 :])
        value = {0: order * (-sign) ** parity}
        for tr in word:
            part = {-2: 0, 0: 0, 2: 0}
            # Upper two-plane. Use the exponent of a, with a positive.
            for start in (1, -1):
                line = start
                power = 0
                coeff = 1
                for i, p, m in tr:
                    field = g[i] if i < 3 else i
                    if field in (0, 1):
                        power += line * (-1) ** field
                        line = -line
                    if field == 2 and sign == 1:
                        coeff *= line
                    if field == 7:
                        coeff = 0
                if line == start:
                    part[power] += coeff
            # Lower two lines are diagonal.
            for line in (1, -1):
                lower = [line, line, line if sign == 1 else -1, 0, 0, 0, -1, line]
                part[0] += prod(lower[g[i] if i < 3 else i] for i, p, m in tr)
            out = {}
            for j, x in value.items():
                for k, y in part.items():
                    if x * y:
                        out[j + k] = out.get(j + k, 0) + x * y
            value = out
        for j, x in value.items():
            co[j] += x
    assert co[2] == -sign * co[-2]
    if sign == 1:
        assert not co[0]
    return Fraction(co[2], 6), Fraction(co[0], 6)


def evaluate(x, row):
    return sum((c * row.get(i, 0) for i, c in x.items()), Fraction())


def first_part(x):
    return {i - WIDTH: c for i, c in x.items() if WIDTH <= i < 2 * WIDTH}


def raw(table, sign):
    filename = "alternating.txt" if sign == 1 else "symmetric.txt"
    entries = []
    for line in (Path(__file__).resolve().parent / filename).read_text().splitlines():
        coefficient, term = line.split(" ", 1)
        entries.append((Fraction(coefficient), term))
    assert len(entries) == (35 if sign == 1 else 104)
    col = combination(entries, check=False)
    assert len(col) == len(entries)
    assert all(w in table.idx for w in col)
    return col


def project(x, sign):
    v = scaled(Fraction(1, 6), flavour_sum(x, -sign))
    y = {}
    for k, c in v.items():
        w, s = reverse(k)
        add(y, c * s, {w: 1})
    return spin_zero(scaled(Fraction(1, 2), add(v, sign, y)))


def verify_column(rows, matrix, test):
    w, t = rows[1]
    b, v = rows[2]
    u = rows[0][0]
    s = u.sign
    x = project(raw(w, s), s)
    earlier = action(x, 4, tree)
    assert earlier and not modulo(
        echelon(t.constraints(True)), [integral(t.proj(earlier))]
    )
    _, z = next(partners(s))
    f = action(x, 4, loop)
    y = add(dict(f), -1, z)
    _, _, sol = stacked(rows, matrix, 2, 2, carry="all")
    correction = opposite(sol, shift(v.proj(y), 2))
    k = project({b.v[i % WIDTH]: c for i, c in correction.items()}, s)
    assert action(k, 4, tree) == scaled(-1, y)
    assert not action(k, 4, loop)
    value = evaluate(w.proj(x), test)
    print("column", s, len(x), len(earlier), len(k), value)
    return value


def run(rows, matrix):
    w, t = rows[1]
    s = w.sign
    u = rows[0][0]
    data = {i: slot(a, s) for i, a in enumerate(w.v)}
    slope = {i: b for i, (b, c) in data.items() if b}
    probe = {i: z for i, (b, c) in data.items() if (z := (b if s == 1 else 6 * b + c))}
    assert not any(evaluate(x, probe) for x in w.constraints(True))
    for i, a in enumerate(w.v):
        if data[i] != (0, 0):
            k, p = reverse(a)
            assert slot(k, s) == tuple(s * p * x for x in data[i])
    print("support", s, len(slope), len(probe))
    assert verify_column(rows, matrix, probe) == (8 if s == 1 else 96)
    # Universal solutions through order one and finite solutions through
    # order two. All homogeneous additions, including first kernels, are free.
    expected = [[-16], [-24]] if s == 1 else [[-96, -352], [-192, -384]]
    for finite, hi in ((False, 1), (True, 2)):
        _, ker, h = stacked(rows, matrix, 1, hi, finite, carry="all")
        assert not any(evaluate(first_part(z), probe) for z in ker)
        varies = any(evaluate(first_part(z), slope) for z in ker)
        assert varies == (finite and s == -1)
        values = []
        for a, _ in partners(s):
            y = shift(apply(matrix[0], u.proj(a), 1), 1)
            corr = opposite(h, y)
            val = evaluate(first_part(corr), probe)
            assert val.denominator == 1
            values.append(int(val))
        assert values == expected[int(finite)]
        print(
            "Finite",
            finite,
            "through order",
            hi,
            "homogeneous dimension in word inputs",
            len(ker),
            "readings",
            values,
            "slope can change",
            varies,
        )
    return probe
