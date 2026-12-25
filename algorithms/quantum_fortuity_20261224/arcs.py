"""Exact upper and lower bounds along curves through the undeformed theory."""

from collections import Counter, defaultdict
import gzip
import json
from math import comb

from couplings import (
    HERE,
    OUT,
    P,
    T,
    REL,
    ROWS,
    SOURCES,
    add,
    coeff,
    matrix,
    pencil,
)


def chart(entry, cols):
    # q = 1 + a h. Keep a and h as independent polynomial variables.
    residual = defaultdict(dict)
    for i, a, b, m in coeff(entry):
        assert 0 <= i < len(SOURCES)
        c, x, y = cols[i]
        add(residual[a, b], m, c)
        add(residual[a, b], m, x)
        add(residual[a + 1, b + 1], m, x)
        add(residual[a, b + 1], m, y)
    # h^3 (1-a^3)^2 (2+a h)^2 P
    for i in range(3):
        for j in range(3):
            f = (-1) ** i * comb(2, i) * comb(2, j) * 2 ** (2 - j)
            add(residual[3 * i + j, 3 + j], -f, P)
    occupied = set(ROWS)
    assert all(set(v) <= occupied for v in residual.values())
    for target, rel, rank in zip(OUT, REL, [327, 201, 1], strict=True):
        keep = set(target)
        extra = [{k: x for k, x in v.items() if k in keep} for v in residual.values()]
        assert matrix(target, rel).rank() == matrix(target, rel + extra).rank() == rank
    print(
        "Chart preimage",
        len(entry["coefficients"]),
        "coefficients, residual trace ranks 327 201 1",
    )


def contact(entry, beta, cols):
    # d = q-1. Expand d^2 times the old beta functional and add the new jets.
    vec = defaultdict(Counter)
    for i, a, b, m in coeff(beta):
        assert 0 <= i < len(ROWS) and b < 2
        for j in range(a + 1):
            vec[ROWS[i]][j + 2, b] += comb(a, j) * m
    for i, a, b, m in coeff(entry):
        assert 0 <= i < len(ROWS) and b >= 2
        vec[ROWS[i]][a, b] += m

    def read(col):
        z = Counter()
        for j, c in enumerate(col):
            for word, x in c.items():
                for (a, b), m in vec[word].items():
                    z[a, b + (j == 2)] += x * m
                    if j == 1:
                        z[a + 1, b] += x * m
        # Vanishing modulo h^2 (d,h)^3
        return {k: v for k, v in z.items() if v and (k[1] < 2 or sum(k) < 5)}

    for c in cols:
        assert not read(c)
    for rel in sum(REL, []):
        assert not read([rel])
    assert not read([T])
    value = read([P])
    assert value == {(j + 2, 0): v for j, v in enumerate([9, 18, 15, 6, 1])}
    print(
        "Contact test",
        len(entry["coefficients"]),
        "correction coefficients. P:",
        sorted(value.items()),
        "T: 0",
    )


def main():
    data = json.loads(gzip.decompress((HERE / "arcs.json.gz").read_bytes()))
    full = json.loads(gzip.decompress((HERE / "couplings.json.gz").read_bytes()))
    cols = pencil()
    chart(data["chart"], cols)
    contact(data["contact"], full["betaP"], cols)


if __name__ == "__main__":
    main()
