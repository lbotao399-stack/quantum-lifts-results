import local as l
from itertools import product
import sys
from math import comb
from fractions import Fraction as F
from flint import nmod_mat

l.P = int(sys.argv[1])


def inter():
    for a, b in product(range(19), range(2)):
        for m in range(-a - b, a + b + 1):
            rows = [
                (a - m + b - j, j)
                for j in range(2 * b + 1)
                if 0 <= a - m + b - j <= 2 * a
            ]
            cols = [c for c in l.tri(a, b) if c >= abs(m)]
            assert len(rows) == len(cols)
            M = nmod_mat(
                [
                    [l.mod(l.cg(a, b, c, c - m).get(row, 0)) for c in cols]
                    for row in rows
                ],
                l.P,
            ).inv()
            for i, c in enumerate(cols):
                for j, (_, z) in enumerate(rows):
                    if M[i, j]:
                        print(a, b, c, c - m, rows[j][0], z, int(M[i, j]))
    print(-1)
    for k in range(1, 15):
        for i, j in product([0, 1, 3], repeat=2):
            for g, m, z in l.terms(k, i, j):
                print(k, i, j, l.idx(*g), m, l.mod(z))
    print(-1)


def word(k, i, j):
    if i == j and (k + i) % 2:
        return None, 0
    return l.idx(k, "ABC"[i + j]), l.pm(k) if i > j else 1


def insert():
    for k in range(1, 14):
        for i, j in [(0, 0), (0, 1), (1, 1)]:
            a, f = word(k, i, j)
            if not f:
                continue
            for m in range(1, k + 1):
                n = k + 1 - m
                for h in (0, 1):
                    b, v = word(m, i, h)
                    c, u = word(n, 1 - h, j)
                    if v * u:
                        print(a, b, c, -l.pm(i) * m * n * v * u)
    print(-1)


if sys.argv[2] == "cross":
    inter()
else:
    insert()
