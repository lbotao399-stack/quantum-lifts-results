"""Test all lower factors of a putative product at level 26 and eight colours."""

from collections import Counter

from couplings import add
from exact26 import clear_denominators, combination, insert, kernel, reduce_column
from leigh import deg, multiply, split
from lower22 import projection
from products18 import phases
from spaces26 import count, letters, MIXED
from traces18 import eliminate, integral, primitive, project, reverse
from triangle import one
from words22 import clear, identities, jets, project_column, words


def size(d, length, phase, sign, p, n):
    return count(phase, None, p, length, n, slots=d, conjugation=sign)


def groups(d, length, phase, sign, p):
    for a in letters(d, length, phase, p):
        vs = set()
        for t in jets(a, p):
            if tuple(sorted((k, h, g) for k, g, h in t)) < t:
                continue
            for v in words(t):
                w, e = project(v, sign, (-1) ** p)
                if e:
                    vs.add(w)
            clear()
        yield sorted(vs)


def rels(d, length, phase, sign, p):
    dim = size(d, length, phase, sign, p, 11) - size(d, length, phase, sign, p, 8)
    if not dim:
        return []
    rel = []
    piv = {}
    for a in letters(d, length, phase, p):
        for t in jets(a, p):
            if tuple(sorted((k, h, g) for k, g, h in t)) < t:
                continue
            for u in identities(t, 8):
                v = projection(u, sign, p)
                if eliminate(piv, v) is None:
                    rel.append(v)
                    if len(rel) == dim:
                        clear()
                        return rel
            clear()
    raise AssertionError((len(rel), dim))


def possible(d, length, phase, sign, depth):
    """Excess of finite leading solutions over universal ones, modulo input identities."""
    idx, positions, rows, lead = {}, [], [], []

    def index(z, p):
        w = {}
        for k, x in z.items():
            if k not in idx:
                idx[k] = len(idx)
                positions.append((p, len(k)))
            w[idx[k]] = x
        return w

    def op(v, p):
        z = index(projection(split(v, 8, None, 1), sign, p), p)
        if p < depth:
            z.update(index(projection(one(v, 8, None, 1), sign, p + 1), p + 1))
        return z

    r = []
    for p in range(depth, -1, -1):
        for z in rels(d, length + 1 - p, phase, sign, p):
            r.append(index(z, p))
        total = 0
        for vs in groups(d, length - p, phase, sign, p):
            for v in vs:
                assert (
                    sum(sorted((deg[i] for t in v for i, g, h in t), reverse=True)[:3])
                    < 6
                )
                z = op(v, p)
                vcol, f = clear_denominators(z)
                h = {len(lead): f} if not p else {}
                if not p:
                    lead.append(v)
                rows.append((-p, vcol, h))
            total += len(vs)
            clear()
        assert total == size(d, length - p, phase, sign, p, 11)

    freq = Counter(k for _, z, _ in rows for k in z)
    keys = sorted(range(len(positions)), key=lambda i: (positions[i], freq[i], i))
    order = {k: i for i, k in enumerate(keys)}
    full = {}
    tail = {}
    recorded = False
    for p, z, h in sorted(rows, key=lambda x: (x[0], len(x[1]))):
        if not p and not recorded:
            tail = full.copy()
            recorded = True
        insert(full, order, z, h)

    # Every output identity admitting a preimage is tested. Divide out
    # arbitrary corrections and changes by an identity at the source.
    piv = {}
    for v in rels(d, length, phase, sign, 0):
        z = {}
        for w, x in v.items():
            add(z, x, op(w, 0))
        eliminate(piv, integral(reduce_column(tail, integral(z))[0]))

    residual = [reduce_column(full, z)[0] for z in r]
    scaled = [clear_denominators(z) for z in residual]
    sols = kernel([w for w, f in scaled])
    extra = []
    for y in sols:
        v = combination(r, {i: c * scaled[i][1] for i, c in y.items()})
        u = reduce_column(tail, v)[0]
        if eliminate(piv, integral(u)) is None:
            z, t = reduce_column(full, v, witness=True)
            assert not z and t
            w = {}
            for j, c in primitive(integral(t)).items():
                k, e = reverse(lead[j])
                add(w, c, {lead[j]: 1})
                add(w, c * sign * e, {k: 1})
            extra.append(w)
    print(
        "Lower",
        d,
        length,
        phase,
        sign,
        "depth",
        depth,
        "relations",
        len(r),
        "admissible",
        len(sols),
        "extra",
        len(extra),
        flush=True,
    )
    return extra, (len(r), len(sols), len(extra))


def short(d, length, phase, sign):
    """Full tree cohomology is enough for an upper bound on the short factors."""

    def cols(size):
        for vs in groups(d, size, phase, sign, 0):
            yield from vs

    def action(v):
        return projection(split(v, 8, None, 1), sign, 0)

    seen, piv = {}, {}
    for v in cols(length - 1):
        eliminate(seen, integral(action(v)))
    w = []
    for v in cols(length):
        z, f = clear_denominators(action(v))
        y = eliminate(piv, z, {v: f})
        if y and eliminate(seen, y) is None:
            u = {}
            for k, x in y.items():
                j, c = reverse(k)
                add(u, x, {k: 1})
                add(u, x * sign * c, {j: 1})
            w.append(u)
    return w


TESTS = {
    (11, 9, (0, 1, 1), -1): (57, 6, 0),
    (11, 9, (1, 2, 2), -1): (42, 3, 0),
    (11, 9, (2, 0, 0), -1): (45, 6, 0),
    (10, 8, (1, 0, 0), 1): (18, 0, 0),
    (10, 8, (1, 0, 0), -1): (0, 0, 0),
    (9, 8, (1, 1, 1), 1): (6, 3, 3),
    (9, 8, (2, 0, 1), 1): (6, 5, 5),
}


def product_candidates():
    factors = {}
    for d, length in ((2, 2), (3, 2), (3, 3), (4, 3)):
        for phase in phases(d):
            for sign in (-1, 1):
                v = short(d, length, phase, sign)
                if v:
                    assert len(v) == 1
                    complement = tuple(
                        (k - i) % 3 for k, i in zip(MIXED, phase, strict=True)
                    )
                    factors[13 - d, 11 - length, complement, -sign] = v[0]
    assert len(factors) == 11

    def label(d, y, ph, s):
        return (d, y, tuple(sorted(ph)), s)

    assert {label(*k) for k in factors} == {label(*k) for k in TESTS}
    candidates = []
    for key, sizes in TESTS.items():
        d, length, ph, sign = key
        extra, counts = possible(*key, 2 if length == 9 else 0)
        assert counts == sizes
        if extra:
            # The third short fermionic factor and its complement are
            # obtained by exchanging Y and Z in the second one.
            assert {
                h for a, b, h, s in factors if label(a, b, h, s) == label(*key)
            } == {ph, (ph[0], ph[2], ph[1])}
            for u in extra:
                candidates.append(project_column(multiply(factors[key], u), 0, 1))
    assert len(candidates) == 8
    return candidates
