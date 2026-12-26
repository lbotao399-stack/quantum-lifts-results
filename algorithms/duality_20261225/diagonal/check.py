"""The two restrictions used in the three-colour descent. No matrix files."""

from itertools import combinations, combinations_with_replacement
from components import (
    BITS,
    BRACKET,
    clean,
    corrected,
    derive,
    fan,
    lower,
    multiply,
    normal,
    read,
    roots,
    split,
    three,
    threshold,
    traces,
    translate,
)


def pairing(row, z):
    return sum(c * z.get(k, 0) for k, c in row.items())


def weight(w):
    return tuple(sum(bool(x & i) for x in w) for i in (1, 2, 4, 8, 32))


def threshold_row():
    small = read("cartan.txt")
    full = read("split.txt")
    assert len(small) == 39 and len(full) == 187
    assert all(len(w) == 6 and max(w) < 64 and min(w) > 0 for w in small)
    assert all(len(w) == 7 and weight(w) == (3, 3, 3, 1, 1) for w in full)
    # Every possible preimage of the specified support. Drop the constant
    # ghosts only in the input. There is no colour invariance assumption.
    candidates = set(small)
    for w in full:
        for i, j in combinations(range(7), 2):
            a, x = divmod(w[i], 64)
            b, y = divmod(w[j], 64)
            if x & y or (a, b) not in BRACKET:
                continue
            c, _ = BRACKET[a, b]
            tail = w[:i] + w[i + 1 : j] + w[j + 1 :]
            v, s = normal(tail + (c * 64 + x + y,))
            if s and all(t % 64 for t in v):
                candidates.add(v)
    for w in candidates:
        assert pairing(full, derive({w: 1}, split)) == small.get(w, 0)
    print(
        "Cartan row, split row, with ghost, candidate inputs",
        len(small),
        len(full),
        sum(any(t % 64 == 0 for t in w) for w in full),
        len(candidates),
    )
    return small, full


def coefficient():
    small, full = threshold_row()
    u = threshold()
    assert len(u) == 117 and not roots(u, 0) and not derive(u, split)
    v = fan(u)
    assert len(v) == 3465
    x = read("correction.txt.gz")
    assert len(x) == 6669 and all(
        len(w) == 6 and weight(w) == (3, 3, 3, 1, 1) and all(t % 64 for t in w)
        for w in x
    )
    assert derive(x, split) == {w: -c for w, c in v.items()}
    t = corrected(u, 1)
    assert all(corrected(u, b) == t for b in BITS)
    assert len(roots(x, 0)) == 40 and len(t) == 13
    assert pairing(full, v) == 5120 and pairing(small, t) == -5120
    y = roots(x, 0)
    for w, c in t.items():
        y[w] = y.get(w, 0) + c
    y = clean(y)
    assert len(y) == 46 and pairing(small, y) == -10240
    print("Threshold, first fan, correction, residual", len(u), len(v), len(x), 0)
    print("Ordinary, corrected, combined terms", len(roots(x, 0)), len(t), len(y))
    print(
        "Correction, map, total pairing",
        int(pairing(small, x)),
        int(pairing(small, t)),
        int(pairing(small, y)),
    )
    for poly in (x, t, y):
        for w, c in poly.items():
            k, s = normal(tuple((i & ~40) + 4 * (i & 8) + (i & 32) // 4 for i in w))
            assert poly.get(k) == -s * c
    assert all(c == int(c) for c in y.values())
    return {w: int(c) for w, c in y.items()}


def equivariance():
    # Odd derivations anticommute with the split (test letters) and
    # with the first fan on undotted inputs (test pairs).
    letters = [x + 64 * c for x in range(8) for c in range(3)]
    for bit in BITS:
        for op in (lower, translate):

            def act(z):
                return derive(z, op, bit)

            for t in [x + d for x in letters for d in (0, 8, 32, 40)]:
                val = act(split(t))
                assert derive(act({(t,): 1}), split) == {w: -c for w, c in val.items()}
            for pair in combinations_with_replacement(letters, 2):
                if not normal(pair)[1]:
                    continue
                p = {pair: 1}
                val = act(fan(p))
                assert fan(act(p)) == {w: -c for w, c in val.items()}
    print(
        "Split and undotted first fan, all six odd actions including the ghost passed"
    )


def dressed():
    u = threshold()
    v = three(roots(u))
    assert len(roots(u)) == 9 and len(v) == 48
    w = traces((4, 7))
    w.update({k: -a for k, a in traces((6, -5)).items()})
    assert not derive(w, split) and all(not derive(w, translate, b) for b in BITS)
    h = roots(w, 0)
    p = read("primitive.txt")
    assert len(p) == 74 and all(
        len(t) == 12 and weight(t) == (8, 8, 10, 1, 1) for t in p
    )
    z = multiply({(7, 7): 4}, v)
    assert not roots(derive(z, split))
    p0 = None
    for bit in BITS:
        t = corrected(z, bit)
        assert len(t) == 63 and (p0 is None or p0 == t)
        p0 = t
        assert multiply(multiply(h, h), t) == p
        print(
            "Shift",
            bit,
            "two roots",
            len(z),
            "first restriction",
            len(t),
            "dressed",
            len(p),
            "residual",
            0,
        )


def covariance():
    u = roots(threshold())
    for n in range(8):
        z = u
        r = corrected(u, 1)
        for bit in BITS:
            if n & bit:
                r = derive(r, translate, bit)
                z = derive(z, translate, bit)
        assert all(corrected(z, j) == r for j in BITS)
    print(
        "Threshold restrictions of all eight translates in all three backgrounds passed"
    )
    # The undifferentiated diagonal field strengths are spectators for the
    # map until a lowering acts on them. Degree at most three in 2m.
    h = {(4, 7): 2, (5, 6): -2}
    top = multiply(multiply(h, h), three(u))
    for m in (1, 2, 3, 4):
        b = 6 + 2 * m
        x = multiply({(7,) * (2 * m): 1}, top)
        v = three(x, lower)
        a = -(2 * b + 4) * (2 * b + 3) * 2 * b
        assert three(v) == {k: a * c for k, c in x.items()}
        # One fixed background suffices on cycles.
        y = corrected(x, 1)
        for bit in BITS:
            assert corrected(derive(x, lower, bit), 1) == derive(y, lower, bit)
        assert corrected(v, 1) == three(y, lower)
        print(
            "Excitation, two-root terms, lowered terms, top coefficient, commutator residual",
            m,
            len(x),
            len(v),
            a,
            0,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    equivariance()
    coefficient()
    dressed()
    covariance()
