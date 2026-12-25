"""Proof of survival of two product lines in every higher colour dimension."""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json

from couplings import HERE, P, T, SOURCES, ROWS, W, Y, add
from leigh import matrix, split, space, trace_relations
from triangle import one


def column(u, n, q, h, weighted):
    tree = split(u, n, q, h)
    loop = one(u, n, q, h)
    assert not set(tree) & set(loop)
    if not weighted:
        return tree | loop
    return {
        w: x * Fraction(n ** len(w), n ** (len(u) + int(w in loop)))
        for w, x in (tree | loop).items()
    }


def components(u, n):
    a, b, c = [column(u, n, x, y, n < 3) for x, y in [(0, 0), (1, 0), (0, 1)]]
    return {(0, 0): a, (1, 0): add(b, -1, a), (0, 1): add(c, -1, a)}


def pencil(u, n):
    if n:
        return {(*k, 0): v for k, v in components(u, n).items()}
    # The weighted entries have only degrees zero and one in 1/N^2.
    v = components(u, 1)
    w = components(u, 2)
    c = {}
    for k, a in v.items():
        r = add(add({}, Fraction(4, 3), w[k]), Fraction(-1, 3), a)
        c[*k, 0] = r
        c[*k, 1] = add(dict(a), -1, r)
    for x, y in [(1, 1), (-1, 0), (0, 1)]:
        z = {}
        for (i, j, s), col in c.items():
            add(z, Fraction(x**i * y**j, 7 ** (2 * s)), col)
        assert z == column(u, 7, x, y, True)
    return c


def at_minus_one(col):
    r = defaultdict(dict)
    for (a, b, s), c in col.items():
        add(r[0, b, s], (-1) ** a, c)
    return r


def dual(data, cols, name, check):
    v = defaultdict(list)
    den = data["denominator"]
    for i, a, b, s, z in data["coefficients"]:
        assert 0 <= i < len(ROWS) and min(a, b, s) >= 0 and den > 0 and z
        v[ROWS[i]].append((a, b, s, Fraction(z, den)))

    def read(col):
        m = Counter()
        for (a, b, s), words in col.items():
            for w, r in words.items():
                for i, j, t, x in v.get(w, ()):
                    m[a + i, b + j, s + t] += r * x
        return {k: z for k, z in m.items() if z}

    for j, c in enumerate(cols):
        assert not read(c), (name, j, read(c))
    assert [read({(0, 0, 0): p}) for p in [P, T]] == check
    print(name, len(data["coefficients"]), "terms tested on", len(cols), "columns")


def exceptional():
    # At three colours, test the level-11 parent of T on the special orbit.
    n, q, h = 3, 0, -1
    w, s = (4, 0, 1, 0), (1, 0, 2, 1)
    b = (
        trace_relations(w, 5, n)
        + trace_relations(s, 4, n)
        + [split(v, n, q, h) for v in space(s, 3)]
    )
    a = space(w, 5) + space(s, 4)
    from fermat import SG

    cols = [column(v, n, q, h, False) for v in space(w, 4)]
    result = [
        matrix(a, b + x).rank()
        for x in [[split(v, n, q, h) for v in space(w, 4)], cols, cols + [SG]]
    ]
    assert result == [54, 55, 55]
    print("Three-colour first hit on SG at (0,-1)", result)


def main():
    data = json.loads(gzip.decompress((HERE / "ranks.json.gz").read_bytes()))
    f = {(0, 0, 0): -1, (1, 0, 0): -1, (2, 0, 0): 1, (3, 0, 0): 1}
    g = {(0, 0, 0): -1, (1, 0, 0): 1}
    h = {(0, 0, 0): -1, (0, 3, 0): 1}
    for n in [4, 5, 0]:
        tag = str(n) if n else "n"
        cols = [pencil(u, n) for u in SOURCES]
        if n:
            cols += [
                {(0, 0, 0): r}
                for w, y in zip(W, Y, strict=True)
                for r in trace_relations(w, y + 1, n)
            ]
        tests = {"p": [f, {}], "t": [{}, f if n == 4 else g], "l": [h, {}]}
        if n == 4:
            tests["u"] = [{}, h]
        restricted = list(map(at_minus_one, cols))
        for key, answer in tests.items():
            name = tag + key
            dual(data.pop(name), cols if key in "pt" else restricted, name, answer)
    assert not data
    exceptional()


if __name__ == "__main__":
    main()
