"""Test the 21 second images with the full first correction space and all translations."""

from census import clear
from colour18 import identities, gain
from couplings import add
from fermat import scaled
from ordered18 import spaces, matrices, stacked, apply
from partners18 import sources
from primary18 import derivative_columns
from products18 import pairs
from traces18 import integral, modulo, echelon, rank, eliminate, shift
from twined import PHASES
from vacuum import run, evaluate, first_part


def add_cols(piv, cols):
    q = piv.copy()
    for c in cols:
        eliminate(q, integral(c))
    return q


def inc(piv, cols):
    return rank(modulo(piv, [integral(c) for c in cols]))


def translation_checks(r, m, z, x, translations):
    u, t, v = r[0][0], r[1][1], r[2][1]
    trans = [shift(a, 2) for a in translations]
    targets = [shift(a, 2) for a in z]
    counts = []
    for finite in (True, False):
        for lo in (2, 1):
            _, _, base = stacked(r, m, lo, 2, finite)
            space = add_cols(base, trans)
            a, b = inc(base, targets), inc(space, targets)
            assert a == b == (0 if lo == 1 and finite else len(z))
            counts.append(len(space) - len(base))
    result = []
    col = [integral(b) for b in targets]
    # base here is universal, including first preimages and all translations.
    for row, p in ((v, 2), (t, 1)):
        result.append(gain(space, row.rel, p, col))
    for n, rel in zip((5, 6), identities(t), strict=True):
        m2 = matrices(r, n)
        first = [integral(shift(apply(m2[0], u.proj(y), 1), 1)) for y in x]
        assert not modulo(stacked(r, m2, 1, 1)[2], first)
        p = add_cols(stacked(r, m2, 1, 2)[2], trans)
        result.append(gain(p, rel, 1, first))
    print(
        "translations (4 tree/first, U tree/first)",
        counts,
        "last only, middle only, 5, 6",
        result,
        flush=True,
    )
    return counts, result


def quotient(r, m, z, targets):
    w, t = r[1]
    v = r[2][1]
    piv = echelon(v.constraints(True) + [integral(a) for a, b in m[2]])
    middle = echelon(t.constraints(True))
    _, ku, _ = stacked(r, m, 1, 1, carry="all")
    _, kf, _ = stacked(r, m, 1, 1, True, carry="all")
    universal = [first_part(a) for a in ku]
    full = [first_part(a) for a in kf]
    products = list(pairs(w, 1, 0))
    derivatives = derivative_columns(w, 7, 1, True, 0)

    def image(y):
        assert not inc(middle, [apply(m[1], y, 0)])
        return apply(m[1], y, 1)

    s, d, b, f = (
        [image(y) for y in g] for g in (universal, derivatives, products, full)
    )
    # Translations of the actual first sources versus all target translations.
    assert not inc(add_cols(piv, targets), d)
    assert not inc(add_cols(piv, f), targets + z)
    # The universal image is already in the product/translation image.
    exact = add_cols(piv, b + d)
    assert not inc(exact, s + targets)
    large = add_cols(piv, b + s + targets)
    assert len(large) == len(exact)
    counts = [inc(piv, x) for x in (s, b, b + d, f)]
    outside = inc(exact, z)
    assert outside == counts[3] - counts[2]
    assert [inc(exact, [a]) for a in z] == (
        ([1] if w.sign == 1 else [0, 0, 0, 1, 1]) if w.ph == (1, 1, 1) else [0] * len(z)
    )
    print(
        "p=1 words, identities, universal and finite tree kernels",
        len(w.v),
        len(w.rel),
        len(ku),
        len(kf),
    )
    print(
        "first ranks from universal, products, products with derivatives, full",
        counts,
        "gain of partners",
        outside,
    )
    if w.ph != (1, 1, 1):
        return counts
    if w.sign == -1:
        assert not inc(exact, [add(scaled(3, z[-1]), -1, z[-2])])
    test = run(r, m)
    # Adjoin one row to the graph of the finite first differential. A
    # vertical vector is impossible exactly when these two ranks agree.
    lifted = [
        c | ({-1: q} if (q := evaluate(a, test)) else {})
        for a, c in zip(full, f, strict=True)
    ]
    assert inc(large, lifted) == inc(large, f) == 1
    assert not any(evaluate(a, test) for a in universal + products + derivatives)
    values = [8] if w.sign == 1 else [0, 0, 0, 96, 32]
    g = add_cols(large, lifted)
    assert not inc(
        g, [a | ({-1: c} if c else {}) for a, c in zip(z, values, strict=True)]
    )
    print("values on partner preimages", values)
    # A preimage also needs a one-ghost matter term. Its necessity is
    # independent of the probe of the two-ghost gauge term.
    sub = m.copy()
    sub[1] = [
        a
        for k, a in zip(w.v, m[1], strict=True)
        if sum(j == 7 for tr in k for j, _, _ in tr) != 1
    ]
    reduced = stacked(r, sub, 1, 2, True)[2]
    reduced = add_cols(reduced, [shift(c, 2) for c in b + s + targets])
    assert inc(reduced, [shift(c, 2) for c in z]) == 1
    return counts


def one(sign, ph):
    r = spaces(sign, ph, 7)
    m = matrices(r)
    u, v = r[0][0], r[2][1]
    cols = list(sources(u))
    z = [v.proj(a) for _, a in cols]
    t = derivative_columns(v, 8, 2, False, 0)
    # Every parent is already universally closed, with any trace identities
    # allowed after evaluation. All are made of scalars and first ghost jets.
    print("C", sign, ph, "partners", len(z))
    summary = [0] * 4
    if cols:
        _, summary = translation_checks(r, m, z, [x for x, _ in cols], t)
    y = quotient(r, m, z, t)
    clear()
    return y + summary


def check():
    total = [0] * 8
    for sign in (-1, 1):
        for h, ph in enumerate(PHASES):
            result = one(sign, ph)
            total = [
                x + (6 if h == 3 else 1) * y for x, y in zip(total, result, strict=True)
            ]
    assert total == [31, 90, 92, 94, 20, 0, 18, 21]
    print("First ranks, last-only and middle-only residuals, five, six", total)
    assert (240 * 32 + 144 * 96) == 7 * 3072
    print(
        "The surviving product reads 3072. The alternating reading survives its removal."
    )
