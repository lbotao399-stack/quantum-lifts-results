"""Tree spectra of the separated inputs at four colours and a twined count."""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import lcm

from birth import cyclic, substitute
from fermat import action, tree
from leigh import derivative, space, trace_relations
from short_pairs import gain
from singlets import rotate
from traces18 import echelon, eliminate, integral, reverse
from twined import centralizer, colour, partitions, polynomial

from contour import YZ, D, K, U, V, W, exchange, intermediate, plus, residue, words


@cache
def representative(w, sign, swap):
    ((u, x),) = substitute({w: 1}, (0, 2, 1)).items()
    k, s = reverse(w)
    r, f = reverse(u)
    orb = [(w, 1), (u, x * swap), (k, s * sign), (r, x * f * swap * sign)]
    z, b = min(orb)
    return (None, 0) if (z, -b) in orb else (z, b)


def project(v, sign, swap):
    out = Counter()
    for w, a in v.items():
        k, s = representative(w, sign, swap)
        if s:
            out[k] += s * a
    return {k: x for k, x in out.items() if x}


@cache
def inputs(d, p, m, y, c, h):
    if y < 2 or min(d, p, m) < 0 or d + p + m < y:
        return ()
    return tuple(k for k in space((d, 0, p, m), y) if representative(k, c, h) == (k, 1))


@cache
def relations(d, p, m, y, c, h):
    if y < 5:
        return []
    return [integral(project(v, c, h)) for v in trace_relations((d, 0, p, m), y, 4)]


@cache
def boundaries(d, p, m, y, c, h):
    return echelon(
        relations(d, p, m, y, c, h)
        + [integral(project(tree(w, 4), c, h)) for w in inputs(d, p, m, y - 1, c, h)]
    )


@cache
def cycles(d, p, m, y, c, h):
    den = boundaries(d, p, m, y, c, h).copy()
    mat = echelon(relations(d, p, m, y + 1, c, h))
    out = []
    for t in inputs(d, p, m, y, c, h):
        z = project(tree(t, 4), c, h)
        v = eliminate(mat, integral(z), {t: lcm(*(x.denominator for x in z.values()))})
        if v and eliminate(den, v) is None:
            out.append(v)
    return out


def counts(j, c, h, spin):
    # Twice right spin. The negative levels used in index subtraction are empty.
    out = Counter()
    for dots in range(spin, j // 3 + 1, 2):
        if (j - 3 * dots) % 2:
            continue
        d = (j - 3 * dots) // 2
        m = (dots - spin) // 2
        p = m + spin
        for y in range(2, d + dots + 1):
            k = len(cycles(d, p, m, y, c, h)) - len(cycles(d, p + 1, m - 1, y, c, h))
            assert k >= 0
            if k:
                out[d + dots - y] += k
    return out


@cache
def index(j, c, h, spin):
    # In the untwisted term keep D-neutral weights. A reflection interchanges
    # the two charged eigenspaces, so its entire trace is on neutral weights.
    n = Fraction(0)
    for y in range(2, j // 2 + 1):
        for perm in partitions(y):
            for transpose in (0, 1):
                weight = Fraction(
                    c**transpose * colour(perm, 4, transpose), 4 * centralizer(perm)
                )
                for swap in (0, 1):
                    for (lev, p, m, ph), val in polynomial(
                        perm, transpose, swap
                    ).items():
                        if lev != j or p - m not in (spin, spin + 2):
                            continue
                        if swap or ph[1] == ph[2]:
                            n += weight * h**swap * val * (1 if p - m == spin else -1)
    assert n.denominator == 1
    return int(n)


def spectrum(j, c, h):
    blocks = ((j, 0), (j - 3, 1), (j - 6, 0))
    (a, b, f) = [counts(k, c, h, s) for k, s in blocks]
    signed = [index(k, c, h, s) for k, s in blocks]
    for row, z, (_, s) in zip((a, b, f), signed, blocks, strict=True):
        assert sum((-1) ** (t + s) * m for t, m in row.items()) == z
    primary = Counter(a)
    primary.subtract({t + 1: m for t, m in b.items()})
    primary.update({t + 2: m for t, m in f.items()})
    primary = Counter({t: m for t, m in primary.items() if m})
    assert all(x > 0 for x in primary.values())
    print(
        "j C exchange",
        j,
        c,
        h,
        "raw",
        sorted(a.items()),
        "primary",
        sorted(primary.items()),
        "index",
        signed,
    )
    return a, primary


def certify(z, d, y, c, h):
    for v in z:
        assert v and exchange(v) == {k: h * x for k, x in v.items()}
        assert all(
            reverse(w)[0] in v and v[reverse(w)[0]] == c * reverse(w)[1] * x
            for w, x in v.items()
        )
        assert set(v) <= set(space((d, 0, 0, 0), y))
        assert not gain(
            echelon(trace_relations((d, 0, 0, 0), y + 1, 4)), [action(v, 4, tree)]
        )
    return gain(boundaries(d, 0, 0, y, c, h), [project(v, c, h) for v in z])


def run():
    assert spectrum(4, 1, 1) == ({0: 2}, {0: 2})
    assert spectrum(8, -1, -1) == ({1: 1}, {1: 1})
    assert spectrum(10, 1, -1) == ({1: 3}, {1: 3})
    assert spectrum(10, -1, 1) == ({2: 1, 1: 1}, {2: 1})
    assert spectrum(14, -1, 1) == ({2: 14, 1: 12, 0: 3}, {2: 12, 1: 6, 0: 3})
    assert spectrum(14, -1, -1) == ({2: 8, 1: 8, 0: 14}, {2: 7, 1: 6, 0: 14})
    # Direct spin-zero derivative in the only competing statistics at j=10.
    # The j=7 vector has a single dot, hence right spin one half.
    den = boundaries(2, 1, 1, 3, -1, 1)
    z = [
        project(plus(derivative(v, 2), -1, derivative(rotate(v, False), 1)), -1, 1)
        for v in cycles(2, 1, 0, 3, -1, 1)
    ]
    assert gain(den, z) == 1
    ranks = [
        certify([YZ, words((1, "XX"))], 2, 2, 1, 1),
        certify([plus(W, -1, exchange(W))], 4, 3, -1, -1),
        certify([V, K, D], 5, 4, 1, -1),
        certify([U], 5, 3, -1, 1),
    ]
    assert ranks == [2, 1, 3, 1]
    print("Rank of the j=10 competing translation", 1, "input ranks", ranks)
    g = intermediate()
    # Rotate the inner residues to D-neutral weights.
    cols = [g, cyclic(residue(V, cyclic(U)[1]))[1], residue(D, U)]
    hits = [
        certify([z for v in cols if (z := plus(v, h, exchange(v)))], 7, 5, -1, h)
        for h in (1, -1)
    ]
    assert hits == [2, 3]
    print("Intermediate residue ranks, even and odd", hits)
