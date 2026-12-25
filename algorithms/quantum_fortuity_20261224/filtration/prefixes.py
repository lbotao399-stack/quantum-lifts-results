"""Independent check using ranks of the maps modulo each tail of identities."""

from ordered18 import matrices, spaces, obstruction
from traces18 import shift, eliminate, echelon
from census import RANKS, clear
from twined import PHASES
from lattices import EXPECTED


def flags(r, m):
    sx = [shift(c, p) for p, (_, v) in enumerate(r) for c in v.spin]
    rl = [[shift(c, p) for c in v.rel] for p, (_, v) in enumerate(r)]
    di = [obstruction(m, p, x) for p, (w, t) in enumerate(r) for x in w.rel]
    cols = [
        [obstruction(m, p, {i: 1}) for i in range(len(w.v))]
        for p, (w, t) in enumerate(r)
    ]
    E = []
    for b in range(5):
        if b and not rl[b - 1]:
            E.append(E[-1])
            continue
        piv = echelon(sx + sum(rl[b:], []))
        k = len(piv)
        for c in sorted(di, key=len):
            eliminate(piv, c)
        e = [len(piv) - k]
        for t in reversed(cols):
            for c in sorted(t, key=len):
                eliminate(piv, c)
            e.append(len(piv) - k)
        E.append(e[::-1])
    J = [[E[-1][a] - E[b][a] - E[-1][4] + E[b][4] for b in range(5)] for a in range(5)]
    M = [
        [J[a][b] - J[a][b + 1] - J[a + 1][b] + J[a + 1][b + 1] for b in range(4)]
        for a in range(4)
    ]
    assert all(x >= 0 for row in M for x in row)
    assert all(M[i][j] == 0 for i in range(4) for j in range(i))
    return E, J, M


def check():
    total = [[0] * 4 for _ in range(4)]
    for s in (-1, 1):
        for h, ph in enumerate(PHASES):
            r = spaces(s, ph, 7)
            m = matrices(r)
            e, j, z = flags(r, m)
            assert (e[4][0], e[0][0], e[4][4]) == RANKS[s][h]
            d = EXPECTED[s][h]
            assert z == [
                [d[3], d[6], 0, 0],
                [0, d[4], d[7], 0],
                [0, 0, d[5], 0],
                [0, 0, 0, 0],
            ]
            print(
                "C",
                s,
                ph,
                "intersection dimensions",
                j,
                "connected pairs",
                z,
                flush=True,
            )
            for i in range(4):
                for k in range(4):
                    total[i][k] += (6 if h == 3 else 1) * z[i][k]
            clear()
    assert total == [[227, 22, 0, 0], [0, 141, 1, 0], [0, 0, 3, 0], [0, 0, 0, 0]]
    print("Independent connecting calculation", total)
