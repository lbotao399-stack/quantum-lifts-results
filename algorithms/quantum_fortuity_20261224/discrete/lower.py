"""Invariant factor bounds for the physical primary comparison at level 18."""

from collections import Counter
from functools import cache
from math import lcm

from birth import substitute
from leigh import space, trace_relations, derivative
from fermat import tree, loop
from traces18 import reverse, echelon, eliminate, integral, modulo, rank


@cache
def representative(word, sign):
    ((w, q),) = substitute({word: 1}, (1, 0, 2)).items()
    v, t = reverse(word)
    z, r = reverse(w)
    orbit = [(word, 1), (w, q), (v, t * sign), (z, r * q * sign)]
    k, y = min(orbit)
    return (None, 0) if (k, -y) in orbit else (k, y)


def project(col, sign):
    v = Counter()
    for w, x in col.items():
        t, a = representative(w, sign)
        if a:
            v[t] += x * a
    return {t: x for t, x in v.items() if x}


@cache
def inputs(w, y, s):
    x, p, m = w
    if y < 2:
        return ()
    return tuple(
        k
        for c in range(3)
        for k in space((x, c, p, m), y)
        if representative(k, s) == (k, 1)
    )


@cache
def ids(w, y, s):
    x, p, m = w
    return [
        v
        for c in range(3)
        for a in trace_relations((x, c, p, m), y, 4)
        if (v := project(a, s))
    ]


@cache
def boundaries(w, y, s):
    return echelon(
        ids(w, y, s) + [integral(project(tree(t, 4), s)) for t in inputs(w, y - 1, s)]
    )


@cache
def cycles(w, y, s):
    # Keep leading cycles modulo tree boundaries and identities.
    basis = boundaries(w, y, s).copy()
    piv = echelon(ids(w, y + 1, s))
    out = []
    for t in inputs(w, y, s):
        v = project(tree(t, 4), s)
        z = eliminate(piv, integral(v), {t: lcm(*(x.denominator for x in v.values()))})
        if z and eliminate(basis, z) is None:
            out.append(z)
    return out


@cache
def survivors(w, y, s):
    d, p, m = w
    t = cycles(w, y, s)
    if d < 3:
        return t, []
    piv = boundaries((d - 3, p + 1, m + 1), y, s).copy()
    K = []
    im = []
    for j, v in enumerate(t):
        z = Counter()
        for k, x in v.items():
            for u, a in project(loop(k, 4), s).items():
                z[u] += x * a
        a = integral(z)
        b = eliminate(piv, a, {j: lcm(*(x.denominator for x in z.values()))})
        if b is None:
            im.append(a)
        else:
            vec = Counter()
            for i, x in b.items():
                for k, y0 in t[i].items():
                    vec[k] += x * y0
            K.append({k: z for k, z in vec.items() if z})
    assert len(K) + len(im) == len(t)
    return K, im


def dimensions(w, y, s):
    d, p, m = w
    t = cycles(w, y, s)
    v, im = survivors(w, y, s)
    inc = survivors((d + 3, p - 1, m - 1), y, s)[1] if p and m else []
    base = boundaries(w, y, s).copy()
    new = base.copy()
    for a in inc:
        assert eliminate(new, a) is None
    assert rank(modulo(new, v)) == len(v) - len(inc)
    full = (len(t), len(t) - len(im) - len(inc))
    answers = []
    for r, (u, den) in enumerate(((t, base), (v, new))):
        cols = []
        for j, h in ((1, p), (2, m)):
            if not h:
                continue
            parent = d, p - int(j == 1), m - int(j == 2)
            for col in survivors(parent, y, s)[0] if r else cycles(parent, y, s):
                cols.append(integral(project(derivative(col, j), s)))
        count = rank(modulo(den, cols))
        assert rank(modulo(den, cols + u)) == full[r]
        answers.append(full[r] - count)
    return full, answers


def spectra():
    # Keys are level, twice highest left spin, twice right spin and C.
    weights = [Counter() for _ in range(4)]
    for j in (6, 9, 12):
        for dots in range(j // 3 + 1):
            if (j - 3 * dots) % 2:
                continue
            d = (j - 3 * dots) // 2
            for m in range(dots // 2 + 1):
                p = dots - m
                for y in range(2, d + dots + 1):
                    t = d + dots - y
                    for sign in (-1, 1):
                        w = d, p, m
                        if not inputs(w, y, sign):
                            continue
                        a, b = dimensions(w, y, sign)
                        for v, n in zip(weights, [*a, *b], strict=True):
                            v[j, t, p - m, sign] += n
    results = []
    for rows in weights:
        small = Counter()
        for (j, t, h, s), n in rows.items():
            mult = n - rows[j, t, h + 2, s]
            assert mult >= 0
            if mult:
                small[j, t, h, s] = mult
        results.append(small)
    # Independently undo both translation series.
    for raw, pr in zip(results[:2], results[2:], strict=True):
        for j in (6, 9, 12):
            for t in range(5):
                for h in range(5):
                    for s in (-1, 1):
                        d = (
                            raw[j, t, h, s]
                            - raw[j - 3, t - 1, h + 1, s]
                            - raw[j - 3, t - 1, h - 1, s]
                            + raw[j - 6, t - 2, h, s]
                        )
                        assert d == pr[j, t, h, s], (j, t, h, s, d, pr[j, t, h, s])
    return results[2:]


def channels(prim, t, sign):
    ans = Counter()
    for i, x in sorted(prim.items()):
        for f, y in sorted(prim.items()):
            j, r, h, c = i
            l0, u, k, b = f
            if i > f or j + l0 > 18 or c * b != sign:
                continue
            m = (18 - j - l0) // 3
            if r + u + m != t or not abs(h - k) <= m <= h + k or (h + k - m) % 2:
                continue
            if i == f:
                symmetry = (-1) ** (h + r + (2 * h - m) // 2 + m)
                n = x * (x + symmetry) // 2
            else:
                n = x * y
            if n:
                ans[i, f, m] += n
    return ans


def run():
    for i, v in enumerate(spectra()):
        assert {k: n for k, n in v.items() if k[0] == 9} == {
            (9, 0, 1, -1): 11,
            (9, 2, 1, 1): 1,
        }
        print("Lower primaries", i, sorted(v.items()))
        for t, s in ((2, -1), (1, 1)):
            c = channels(v, t, s)
            if t == 2:
                assert c == {((9, 0, 1, -1), (9, 2, 1, 1), 0): 11}
            elif i == 0:
                assert c == {((6, 0, 0, 1), (12, 1, 0, 1), 0): 12}
            else:
                assert not c
            print("Products", i, t, s, sorted(c.items()), "ceiling", sum(c.values()))


if __name__ == "__main__":
    run()
