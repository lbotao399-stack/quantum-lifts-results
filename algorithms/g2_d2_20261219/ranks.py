"""Full characteristic-zero rank squeezes in the source and first correction."""

from functools import cache

import numpy as np

from blocks import (
    S,
    V,
    apply,
    clear,
    combine,
    concatenate,
    key,
    pack,
    parse,
    rowcol,
    total,
    verify_diagonal,
)
from characters import divs
from field import con, rank
from linear import certify, indices
from young import layout, rest


def random_columns(n, k, seed):
    # Proposals only. Every rank contribution is tested by exact elimination.
    return np.random.default_rng(11737 + seed).integers(
        -125, 126, size=(n, k), dtype="b"
    )


def source():
    assert verify_diagonal(S, "2233", "233", [2183]) == 2183
    A = pack(S, "22223", "2223")
    G = random_columns(18396, 24, 191)
    _, d, R = verify_diagonal(S, "22223", "2223", [11558], apply(A, G))
    assert not R.any()
    U = apply(pack(S, "22223", "22222"), combine(G, d))
    _, _, E = verify_diagonal(S, "222222", "22222", [7690], U)
    assert rank(con(E)) == 6
    r = 2183 + 11558 + 7690 + 6
    print("source twelve", r, "including six transfers", flush=True)
    a = sum(
        verify_diagonal(S, x, x[1:], [k])
        for x, k in [("233", 520), ("2223", 8980), ("22222", 13860)]
    )
    b = sum(
        verify_diagonal(S, x, x[1:], [k]) for x, k in [("223", 3201), ("2222", 12508)]
    )
    assert a + b == sum(total(S, 14).values()) == 39069
    assert r + a + 1 == sum(total(S, 13).values()) == 44798
    print("source", r, a, b, flush=True)


@cache
def tagend(t, s, a, w):
    h, B, E, D = rest(t, s, a, w)
    if len(w) == 1:
        return np.full(h, list(divs(t, w[0])).index(s), dtype="i")
    y = np.concatenate([tagend(t, u, b, w[1:]) for u, b, k in B])
    if E is None:
        return y
    o = y[np.argmax(E != 0, axis=0)]
    for j in range(0, len(E), 400):
        assert not ((E[j : j + 400] != 0) & (y[j : j + 400, None] != o)).any()
        assert not ((D[:, j : j + 400].T != 0) & (y[j : j + 400, None] != o)).any()
    return o


def triple(t, x, values, rhs=None):
    """Each final three-slot strip is untouched by a two-to-one-plus-one split."""
    rm, cm = [], []
    for v in [x[1:], x]:
        w = parse(v)
        q = layout(t, w)[1]
        tags = np.concatenate(
            [np.tile(tagend(t, s, a, w), n) for (s, a), (_, n, b) in q.items()]
        )
        (rm if v != x else cm).extend(tags.tolist())
        tagend.cache_clear()
        clear()
    for j in range(len(values)):
        r, c = rowcol(indices(key(t, x, x[1:]) + "+" + str(j)))
        assert (np.array(rm)[r] == j).all() and (np.array(cm)[c] == j).all()
    return verify_diagonal(t, x, x[1:], values, rhs)


def upper(t):
    values = [467, 23519, 67694] if t == V else [1010, 28955, 65270]
    r = sum(
        verify_diagonal(t, x, x[1:], [k]) for x, k in zip(("24", "223", "2222"), values)
    )
    assert r == (91680 if t == V else 95235)
    return r


def first_squeeze():
    a = verify_diagonal(V, "22222", "2222", [73341])
    b = triple(V, "2223", [26320, 40409])
    c = certify("hi12", concatenate("hi12", V, ["34", "224", "233"], ["24", "33"]))
    assert c == 7640
    d = upper(V)
    assert a + b + c == 147710 and a + b + c + d == sum(total(V, 13).values())
    print("first correction", a + b + c, d, flush=True)
