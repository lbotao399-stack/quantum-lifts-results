"""Independent SO(17) calculation from literal jet mergers and the native pair rule.

This file does not import the trace resolvent, any orthogonal descent code,
or a stored rank or coefficient.  The two input word operations are upstream.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
WORK = (
    ROOT
    / "algorithms"
    / "su3_independent_prime_20261118"
    / "runtime"
    / "work"
    / "cluster-next-v2.nosync"
    / "work"
)
VENDOR = WORK / "so8-bmn" / "vendor"
PAIR = WORK / "so8-protected"
sys.path[:0] = [str(PAIR), str(VENDOR)]
from fortuity.full.letters import Q_letter
from q1d_exact import Q1d_multi

L, M = (1, 0, ()), (0, 1, ())
PHI = [(0, 0, (i,)) for i in range(3)]
I = (1, 0, 0, 1)
AUX = ((1, 0, 0, -1), (0, 1, 0, 0), (0, 0, 1, 0))
PERM = tuple(permutations(range(3)))
PAIRS = tuple((a, b) for a in range(3) for b in range(a, 3))
ONE = {(0, 0, ()): F(1)}


def sign(p):
    return (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1 :])


def add(d, b, n=1):
    for k, v in b.items():
        d[k] = d.get(k, 0) + v * n
        if not d[k]:
            del d[k]
    return d


def scale(a, n):
    return add({}, a, n)


def times(*rows):
    # Keys are (quantum order, power of y, monomial of the scalar Gram entries).
    # Keep all terms through order four and through six uncontracted slots.
    a = ONE
    for b in rows:
        v = Counter()
        for (j, k, u), c in a.items():
            for (h, i, w), f in b.items():
                if j + h <= 4 and len(u) + len(w) <= 3:
                    v[j + h, k + i, tuple(sorted(u + w))] += c * f
        a = {k: x for k, x in v.items() if x}
    return a


def exponential(a):
    result, term = ONE.copy(), ONE
    # All nonconstant terms have either a Gram entry or positive order.
    assert not a.get((0, 0, ()))
    for n in range(1, 8):
        term = scale(times(term, a), F(1, n))
        add(result, term)
    assert not times(term, a)
    return result


def matrix(a, b):
    return tuple(
        a[2 * i] * b[j] + a[2 * i + 1] * b[j + 2] for i in range(2) for j in range(2)
    )


@cache
def mat(w):
    return matrix(mat(w[:-1]), AUX[w[-1]]) if w else I


def tr(w):
    m = mat(w)
    return m[0] + m[3]


class Native:
    def __init__(self):
        self.calls = 0
        self.traces = 0
        self.edges = 0
        self.tables = {}
        for mixed in (False, True):
            tab = {(): scale(ONE, 1 if mixed else 17)}
            for i, j in product(range(3), repeat=2):
                k = PAIRS.index(tuple(sorted((i, j))))
                tab[i, j] = {(0, int(mixed), (k,)): F(1)}
            self.tables[mixed] = tab

    def trace(self, word):
        markers = tuple(j for j in word if not j[2])
        w = tuple(j[2][0] for j in word if j[2])
        if not markers:
            return self.tables[False].get(w, {})
        if markers in ((L, M), (M, L)):
            return scale(self.tables[True].get(w, {}), 1 if markers[0] == L else -1)
        # Single gauginos vanish on the centred test. Repeats square to zero.
        return {}

    @cache
    def swap(self, w, mixed):
        i, j = w[:2]
        assert i != j
        if i > j:
            return scale(self.swap((j, i) + w[2:], mixed), -1)
        jet = (0, 0, (i, j))
        assert Q_letter(jet) == ((1, PHI[i], PHI[j]), (-1, PHI[j], PHI[i]))
        row = (jet,) + tuple(PHI[k] for k in w[2:]) + ((L, M) if mixed else ())
        action = Q1d_multi((row,), 17, "SO_odd")
        self.calls += 1
        out = {}
        for traces, c in action.items():
            # The ordered difference has sign minus the positive pair action.
            add(out, times(*(self.trace(t) for t in traces)), -c)
        return {(h + 1, k, g): v for (h, k, g), v in out.items()}

    def solve(self, labels, mixed):
        # Recover every coefficient by adjacent differences and zero mean
        # over a fixed content. Do not assume cyclicity when solving.
        tab = self.tables[mixed]
        tmp = {}
        avg = {}
        for w in labels:
            idx = next((i for i in range(len(w) - 1) if w[i] > w[i + 1]), None)
            if idx is None:
                val = {}
            else:
                i = idx
                u = w[:i] + (w[i + 1], w[i]) + w[i + 2 :]
                val = add(tmp[u].copy(), self.swap(w[i:] + w[:i], mixed))
            # Only pure terms need to be kept at orders two and three.
            v = {k: x for k, x in val.items() if k[0] <= 1 or not k[2]}
            tmp[w] = v
            add(avg, v)
        avg = scale(avg, F(-1, len(labels)))
        for w, v in tmp.items():
            tab[w] = add(v, avg)
        self.traces += len(labels)
        for w in labels:
            a = tab[w]
            assert a == tab[w[1:] + w[:1]]
            assert a == scale(tab[w[::-1]], (-1) ** len(w))
            for i in range(len(w) - 1):
                if w[i] <= w[i + 1]:
                    continue
                u = w[:i] + (w[i + 1], w[i]) + w[i + 2 :]
                diff = add(a.copy(), tab[u], -1)
                v = self.swap(w[i:] + w[:i], mixed)
                assert diff == {k: x for k, x in v.items() if k[0] <= 1 or not k[2]}
                self.edges += 1

    def fill(self):
        for n in (3, 5, 6, 7, 9):
            blocks = defaultdict(list)
            for w in product(range(3), repeat=n):
                c = tuple(w.count(i) for i in range(3))
                if min(c) == 0 or (n in (6, 9) and max(c) != min(c)):
                    continue
                blocks[c].append(w)
            for labels in blocks.values():
                for mixed in (False, True):
                    self.solve(labels, mixed)
        # With no Gram entry at order two or three all subwords are pure.
        # At order one there are at most two output factors of size at most two.
        # Thus the indicated contents exhaust every required trace-log term.

    def rows(self):
        self.fill()
        log, variation, mixed = {}, {}, ONE.copy()
        C = [[{} for _ in range(3)] for _ in range(3)]
        for w, val in self.tables[False].items():
            if w:
                add(log, val, F((-1) ** (len(w) + 1) * tr(w), 2 * len(w)))
        for w, val in self.tables[True].items():
            if not val:
                continue
            n = len(w)
            if n:
                add(variation, val, F((-1) ** (n + 1) * tr(w) * w.count(0), 2 * n))
                add(mixed, val, F((-1) ** n * tr(w), 2))
            for i, j in product(range(3), repeat=2):
                x = sum(tr((i,) + w[:k] + (j,) + w[k:]) for k in range(n + 1))
                if x:
                    add(C[i][j], val, F((-1) ** n * x, 2))
        parts = {}
        for p in PERM:
            # Move all three minus markers after the three plus markers.
            add(parts, times(*(C[i][j] for i, j in enumerate(p))), -sign(p))
        common = times(exponential(log), parts)
        e = scale(mixed, 2)
        return [
            scale(times(common, e, e, e, e), F(1, 24)),
            scale(times(common, e, e, e), F(1, 6)),
            scale(times(common, variation, variation, variation), F(1, 6)),
        ]


@cache
def gram(g):
    # Expand each symmetric Gram entry as a sum over the three scalar rows.
    # Apply the full pair of determinant derivatives in the original X.
    assert len(g) == 3
    terms = Counter()
    for rows in product(range(3), repeat=3):
        w = tuple(sorted(3 * i + j for i, k in zip(rows, g) for j in PAIRS[k]))
        terms[w] += 1
    v = 0
    for p, q in product(PERM, repeat=2):
        m = tuple(sorted(3 * i + j for z in (p, q) for i, j in enumerate(z)))
        v += (
            terms[m]
            * sign(p)
            * sign(q)
            * prod(factorial(c) for c in Counter(m).values())
        )
    return F(v, 144)


def extract(row, r):
    values = [F(0)] * 5
    for (j, k, g), v in row.items():
        if j == r and not g:
            assert not k
            values[4] += v
        if j == r - 2 and len(g) == 3:
            values[k] += gram(g) * v
    return values


def report():
    work = Native()
    rows = work.rows()
    projections = [extract(x, r) for x, r in zip(rows, (3, 3, 4))]
    A, B, W = projections
    v = [w + (a - b) / 24 for a, b, w in zip(A, B, W)]
    assert A[0] * B[1] != A[1] * B[0]
    assert v == [0, 0, 0, 0, F(1, 72)], v
    assert -v[-1] * factorial(4) * factorial(5) * factorial(6) / 2 == -14400
    return dict(
        native_calls=work.calls,
        word_values=work.traces,
        swap_checks=work.edges,
        columns=[
            "grade2 constant",
            "grade2 linear",
            "grade2 quadratic",
            "grade2 cubic",
            "grade0",
        ],
        rows=[[str(z) for z in w] for w in projections],
        combined=list(map(str, v)),
        differential=-14400,
    )


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for f in [
        Path(__file__),
        PAIR / "q1d_exact.py",
        *(
            VENDOR / "fortuity" / "full" / s
            for s in ("letters.py", "words.py", "q1.py")
        ),
    ]:
        print(hashlib.sha256(f.read_bytes()).hexdigest(), f.relative_to(ROOT))
    print(json.dumps(report(), indent=2))
    print("NATIVE FOURTH ORDER PASSED")


if __name__ == "__main__":
    main()
