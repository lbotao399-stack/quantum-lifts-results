"""Sparse exterior polynomials in the remaining trace symbols.

Keep blocks by (cut order, H, E, F) and exact common denominators.
The integer on the right of a monomial counts pairs of single shifts.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import factorial, gcd, lcm, prod


@lru_cache(65536)
def multiply(a, b):
    x, i = a
    y, j = b
    lhs = [u for u in x if u[0] in "LM"]
    rhs = [v for v in y if v[0] in "LM"]
    if any(u in rhs for u in lhs):
        return None, 0
    return (tuple(sorted(x + y)), i + j), (-1) ** sum(u > v for u in lhs for v in rhs)


def symbol(cuts, terms):
    return (cuts, *(sum(int(x[j]) for x in terms) for j in (1, 2, 3)))


@lru_cache(8192)
def degree(x, y):
    return tuple(a + b for a, b in zip(x, y))


def parity(p):
    return (-1) ** sum(x > y for j, x in enumerate(p) for y in p[j + 1 :])


class Ring:
    def __init__(self, r, s, k):
        self.target = (r - s, s, s + k, s + k)
        self.zero = Polynomial(self, {}, 1)
        self.one = self.term()
        self.pair = self.term(pairs=1)

    def term(self, h=0, x=(), pairs=0):
        b = symbol(h, x)
        if self.keep(b):
            return Polynomial(self, {b: {(x, pairs): 1}}, 1)
        return self.zero

    def keep(self, b):
        return all(x <= y for x, y in zip(b, self.target))

    def collect(self, rows):
        bottom = lcm(*(x.denominator for x in rows.values()))
        data = defaultdict(dict)
        for (h, m), v in rows.items():
            if v and self.keep(symbol(h, m)):
                data[symbol(h, m)][m, 0] = v.numerator * (bottom // v.denominator)
        return Polynomial(self, dict(data), bottom).reduce()


class Polynomial:
    __slots__ = "ring", "v", "den"

    def __init__(self, ring, v, den):
        self.ring = ring
        self.v = v
        self.den = den

    def __bool__(self):
        return bool(self.v)

    def __len__(self):
        return sum(map(len, self.v.values()))

    def reduce(self):
        g = self.den
        for a in self.v.values():
            for x in a.values():
                g = gcd(g, x)
                if g == 1:
                    return self
        return Polynomial(
            self.ring,
            {b: {i: v // g for i, v in row.items()} for b, row in self.v.items()},
            self.den // g,
        )

    def __add__(self, y):
        if isinstance(y, int):
            if y == 0:
                return self
            y = y * self.ring.one
        if not self:
            return y
        if not y:
            return self
        d = lcm(self.den, y.den)
        u, v = d // self.den, d // y.den
        z = {}
        for b in self.v.keys() | y.v.keys():
            new = {m: c * u for m, c in self.v.get(b, {}).items()}
            for m, c in y.v.get(b, {}).items():
                s = new.get(m, 0) + c * v
                if s:
                    new[m] = s
                else:
                    new.pop(m, None)
            if new:
                z[b] = new
        return Polynomial(self.ring, z, d)

    __radd__ = __add__

    def __sub__(self, y):
        return self + y * (-1)

    def __mul__(self, y):
        if not isinstance(y, Polynomial):
            if not y:
                return self.ring.zero
            if y == 1:
                return self
            return Polynomial(
                self.ring,
                {
                    b: {m: c * y.numerator for m, c in a.items()}
                    for b, a in self.v.items()
                },
                self.den * y.denominator,
            )
        if not self or not y:
            return self.ring.zero
        if self is self.ring.one:
            return y
        if y is self.ring.one:
            return self
        blocks = defaultdict(dict)
        for b, a in self.v.items():
            for e, f in y.v.items():
                key = degree(b, e)
                if not self.ring.keep(key):
                    continue
                out = blocks[key]
                for x, c in a.items():
                    for z, v in f.items():
                        m, sign = multiply(x, z)
                        if sign:
                            out[m] = out.get(m, 0) + c * v * sign
        data = {}
        for key, row in blocks.items():
            w = {i: c for i, c in row.items() if c}
            if w:
                data[key] = w
        return Polynomial(self.ring, data, self.den * y.den)

    __rmul__ = __mul__

    def divided(self, r):
        a = [self.ring.one]
        for i in range(1, r + 1):
            a.append((a[-1] * self * F(1, i)).reduce())
        return a

    def singles(self):
        # The determinant of the outer product of two odd vectors
        # counts the same 2j single insertions j! times.
        q = Counter()
        for b, a in self.v.items():
            for (m, i), v in a.items():
                q[b[0], m] += F(v, self.den * factorial(i))
        return self.ring.collect(q)

    def result(self):
        terms = self.v.get(self.ring.target, {})
        assert not any(i for m, i in terms)
        return {m: F(v, self.den) for (m, i), v in terms.items()}


def prepare(ring, data, n, fourth=False):
    logs = defaultdict(Counter)
    for key, items in data.items():
        for (j, mon), v in items.items():
            if "N000" in mon:
                mon = tuple(x for x in mon if x != "N000")
                v *= n
            if not ring.keep(symbol(j, mon)):
                continue
            logs[key][j, mon] += v
            if key in ("L", "D"):
                scalar = sum(symbol(j, mon)[1:]) + 3 * j
                along = symbol(j, mon)[1] + j
                mark = "D" if key == "D" else ""
                logs[mark + "J"][j, mon] += (along - 3 * int(bool(mark))) * v
                logs[mark + "G"][j, mon] -= (scalar - 2 * int(bool(mark))) * v
    logs["G"][0, ()] = 1
    terms = defaultdict(
        lambda: ring.zero, {k: ring.collect(a) for k, a in logs.items()}
    )
    matrix = {}
    for i, j in product("0123" if fourth else "012", repeat=2):
        ij = "".join(sorted(i + j))
        matrix[i, j, False] = terms[ij] - ring.pair * terms["L" + i] * terms["M" + j]
        matrix[i, j, True] = terms["D" + ij] - ring.pair * (
            terms["DL" + i] * terms["M" + j] + terms["L" + i] * terms["DM" + j]
        )

    def determinant(column, directions="012"):
        z = ring.zero
        for p in permutations(directions):
            factors = [matrix[i, j, i == column] for i, j in zip(directions, p)]
            z += parity(p) * prod(sorted(factors, key=len))
        return z

    det = determinant("").singles()
    variation = sum(map(determinant, "012")).singles()
    extra = determinant("", "0123").singles() if fourth else ring.zero
    return terms, det, variation, extra


def evaluate(r, s, k, n, p, rows, data):
    ring = Ring(r, s, k)
    fourth = any("ab" in tag for _, tag in rows)
    terms, det, ds, extra = prepare(ring, data, n, fourth)
    marks = terms["J"].divided(max(tag.count("w") for _, tag in rows))
    mixed = (terms["G"] * 2).divided(p - 3 - min(j for j, _ in rows))
    a = b = ab = ring.zero
    for (j, tag), weight in rows.items():
        w = tag.count("w")
        m = p - 3 - j - w - tag.count("d") - tag.count("ab")
        assert m >= 0
        coeff = ring.term(h=r - j) * weight
        base = coeff * marks[w] * mixed[m]
        if "ab" in tag:
            ab += base
        elif "s" in tag:
            b += base
            if m:
                a += coeff * marks[w] * mixed[m - 1] * (2 * terms["DG"])
            if w:
                a += coeff * marks[w - 1] * mixed[m] * terms["DJ"]
        elif "d" in tag:
            a += base * terms["D"]
        else:
            a += base
    term = det * (a + b * terms["TD"]) + ds * b + extra * ab
    result = term
    for i in range(1, sum(ring.target) + 2):
        term = term * terms["TL"] * F(1, i)
        if not term:
            break
        result += term
    assert not term
    return result.result()
