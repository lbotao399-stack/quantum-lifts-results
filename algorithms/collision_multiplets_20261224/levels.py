"""Check disjoint source lengths, the growth law, products and numerical pairings."""

from fractions import Fraction
from math import comb
from itertools import product
from origin import kmin
from flavour import count, weights


def by_m(g, J):
    choices = []
    for m in range(1, J // 6 + 1):
        start = kmin(g, m)
        for i in range(4):
            k = J - 20 - 6 * m - i
            if k < start or (g != 3 and k % 2):
                continue
            Y = 11 + 2 * m + k
            assert 4 * m + i == J - Y - 9
            choices.append((Y, (1 if g == 3 else 2) * comb(3, i) * count(start, k)))
    assert len({row[0] for row in choices}) == len(choices)
    return sum(x for _, x in choices)


def by_length(g, J):
    total = 0
    for Y in range(J):
        m, i = divmod(J - Y - 9, 4)
        k = Y - 11 - 2 * m
        if m < 1 or (g != 3 and k % 2):
            continue
        minimum = {3: 11, 4: 20, 6: 36}[g] + (m - 1) * (2 * g - 2)
        if k < minimum:
            continue
        v = (k + 4) * (k + 3) // 2 if k <= minimum + 1 else 3 * (k + 2) * (k + 1)
        total += v * (1, 3, 3, 1)[i] * (1 if g == 3 else 2)
    return total


def verify(g):
    H = 2 * g + 4
    lead = {3: Fraction(156, 125), 4: Fraction(7, 6), 6: Fraction(129, 128)}[g]
    assert lead == 8 * (Fraction(3, H) - Fraction(18, H**2) + Fraction(36, H**3))
    first = 26 + kmin(g, 1)
    seq = []
    for J in range(first, first + 10 * H):
        value = by_m(g, J)
        assert value == by_length(g, J)
        seq.append(value)
    assert not by_m(g, first - 1)
    for r in range(H):
        data = seq[r::H][1:]
        for _ in range(3):
            data = [b - a for a, b in zip(data, data[1:])]
        assert set(data) == {lead * 6 * H**3}
    print(
        "Coxeter number, first levels and total lower bounds:",
        g,
        [(2 * (first + i), v) for i, v in enumerate(seq[:6])],
    )
    print("Period in J, cubic coefficient on every residue:", H, lead)
    return seq


def controls():
    records = 0
    for m in range(1, 101):
        # Undressed and dressed input charges. At a fixed pure scalar coefficient
        # rule out other simple-block lengths with residual graviton count >=2.
        for length, degrees in ((7 + 2 * m, 12 + 6 * m), (11 + 2 * m, 20 + 6 * m)):
            for loss in range(2, length - 6, 2):
                q = (length - loss - 7) // 2
                for r in range(q + 1):
                    i = degrees - loss - (12 + 6 * (q - r) + 4 * r)
                    if 0 <= i <= 3:
                        assert length == 11 + 2 * m and r <= 1
                        records += 1
        for eta, i in product(range(2), range(4)):
            for r in range(m + 2):
                p = m + 1 - r
                if 12 + 6 * p + 4 * r + i == 14 + 6 * m + eta:
                    assert r >= 2
        for g, degree in ((3, 5), (4, 4), (6, 6)):
            k = kmin(g, m)
            b = 6 + 2 * m
            nxt = k + 2 * (degree - 1)
            assert nxt >= kmin(g, m + 1, True)
            spectator = nxt - 2 * (degree - 2)
            assert (b + 2 + k, b, b, b + 5 + k) == (
                4 + 2 * (m + 1) + spectator,
                6 + 2 * m,
                6 + 2 * m,
                7 + 2 * (m + 1) + spectator,
            )
    print(
        "Excitations in grading check, possible shorter terms, all first-order or completed:",
        100,
        records,
    )


def detector():
    for m in range(1, 13):
        row = -2 * (m + 1) * (2 * m + 1) - (2 * m - 1) + 1
        v = 12 * m * (m + 1) * (2 * m + 1) * 2560 * 4**m * (m + 3) * (2 * m + 5) * row
        coefficient = (
            8
            * 122880
            * 4**m
            * m
            * m
            * (m + 1)
            * (m + 2)
            * (m + 3)
            * (2 * m + 1)
            * (2 * m + 5)
        )
        assert coefficient == -8 * v > 0
        if m <= 2:
            print(
                "Excitation, coefficient one, degree-five product pairing:",
                m,
                coefficient,
                81 * coefficient,
            )
            assert coefficient == [1981808640, 169869312000][m - 1]


def examples():
    # Untranslated weights, including the two-orbit interior.
    for g, m, k, w, ans in (
        (3, 1, 11, (13, 12, 12), 1),
        (3, 1, 13, (13, 13, 13), 6),
        (3, 2, 15, (27, 10, 10), 1),
        (3, 2, 19, (31, 10, 10), 1),
        (4, 1, 22, (16, 16, 16), 12),
        (6, 1, 38, (22, 21, 21), 12),
    ):
        b = 6 + 2 * m
        assert k >= kmin(g, m) and (g == 3 or k % 2 == 0)
        offset = tuple(x - b for x in w)
        assert (1 if g == 3 else 2) * weights(kmin(g, m), k)[offset] == ans
        assert 2 * sum(w) == 40 + 12 * m + 2 * k
        print(
            "Example g,m,level,source triple,length,lower bound:",
            g,
            m,
            2 * sum(w),
            w,
            11 + 2 * m + k,
            ans,
        )


def run():
    examples()
    controls()
    detector()
    a, b, c = [verify(g) for g in (3, 4, 6)]
    assert a[:4] == [105, 435, 1305, 3075]
    assert b[:4] == [552, 1656, 4968, 10488]
    assert c[:4] == [1560, 4680, 14040, 29640]
    print(
        "Three-colour lower bounds at j=94,102,124,200:",
        [by_m(3, J) for J in (47, 51, 62, 100)],
    )


if __name__ == "__main__":
    run()
