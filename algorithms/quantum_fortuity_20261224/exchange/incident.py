"""Test whether a direct second term is unavoidable in the incoming undotted classes."""

from census import clear
from ordered18 import matrices, spaces, stacked, apply, incoming
from traces18 import rank, echelon, modulo, integral
from twined import PHASES


def one(sign, ph):
    r = spaces(sign, ph, 6)
    m = matrices(r)
    s = spaces(sign, ph, 7)
    t = matrices(s)
    low = spaces(sign, ph, 5)
    h = matrices(low, classical=True)
    src = r[0][0]
    bounds = [integral(a) for a, b in h[0]] + src.rel
    out = echelon(s[2][1].constraints(True))
    # Nilpotence gives D_0 D_2 = -D_1^2 here. The direct subspace
    # and its split have equal ranks after trace evaluation.
    _, (size, direct) = incoming(r, m, s, t)
    assert size == direct

    def image(a):
        return integral(apply(t[1], apply(m[0], a, 1), 1))

    all_cols = [image({j: 1}) for j in range(len(src.v))]
    assert rank(modulo(out, all_cols)) == direct
    _, survivors, _ = stacked(r, m, 0, 1, True, carry="top")
    base = echelon(bounds)
    states = rank(modulo(base, survivors))
    on_bounds = modulo(out, list(map(image, bounds)))
    on_cycles = modulo(out, list(map(image, survivors)))
    assert rank(on_bounds + on_cycles) == rank(on_bounds)
    print(
        "C",
        sign,
        ph,
        "direct, direct on boundaries, first survivors",
        direct,
        rank(on_bounds),
        states,
    )
    clear()
    return direct, rank(on_bounds), states


def check():
    total = [0] * 3
    for sign in (-1, 1):
        for h, ph in enumerate(PHASES):
            result = one(sign, ph)
            total = [
                x + (6 if h == 3 else 1) * y for x, y in zip(total, result, strict=True)
            ]
    print("All cochains, boundaries, first survivors", total)
    assert total == [99, 90, 26]
