"""Trace-log moments by adjacent exchanges at a fixed number of cuts.

Every label lists the numbers of H,E,F in an ordered scalar trace. In a
monomial the L trace precedes the M trace. S is set to 1 by homogeneity.
"""

from collections import Counter, defaultdict
from functools import cache, lru_cache
from fractions import Fraction
from itertools import combinations


# One sector for K or L, one for the ordinary or M trace. The relevant
# sectors depend on the parity of the number of remaining scalar letters.
def clean(x):
    return {m: v for m, v in x.items() if v}


def add(out, terms, factor):
    for m, v in terms.items():
        out[m] += factor * v


@lru_cache(100000)
def content(w):
    return (w.count("0"), w.count("1"), w.count("2"))


@cache
def initial(c):
    n = sum(c)
    if n == 0:
        return ({(): 1}, {("N000",): 1})
    if n == 1:
        return ({}, {})
    tail = "".join(map(str, c))
    return tuple({(tag + tail,): 1} for tag in ("LM" if n % 2 else "KT"))


@lru_cache(150000)
def rotate(w):
    return min(w[i:] + w[:i] for i in range(len(w)))


def multiply(out, x, y, scale):
    for a, u in x.items():
        for b, v in y.items():
            out[tuple(sorted(a + b))] += scale * u * v


EMPTY = ({}, {})


class Cuts:
    def __init__(self, review=False):
        self.review = review

    def trace(self, h, w):
        c = content(w)
        if h == 0:
            return initial(c)
        if min(c) < h:
            return EMPTY
        return self.reduced(h, rotate(w))

    @lru_cache(40000)
    def reference(self, h, c):
        order = "102" if self.review else "012"
        w = "".join(i * c[int(i)] for i in order)
        if h % 2:
            # The trace of the reversed sorted word is minus this trace.
            a, b = self.sort(h, w[::-1])
            assert all(v % 2 == 0 for z in (a, b) for v in z.values())
            return tuple({m: -v // 2 for m, v in z.items()} for z in (a, b))
        if not self.review:
            return EMPTY
        # Use interleaved blocks as the free trace instead.
        u = "".join(i for j in range(max(c)) for i in "012" if j < c[int(i)])
        return tuple({m: -v for m, v in z.items()} for z in self.sort(h, u))

    @lru_cache(50000)
    def reduced(self, h, w):
        x, y = self.sort(h, w)
        a, b = self.reference(h, content(w))
        add(x, a, 1)
        add(y, b, 1)
        return clean(x), clean(y)

    def sort(self, h, w):
        x, y = Counter(), Counter()
        n = len(w)
        if self.review:
            order = {"1": 0, "0": 1, "2": 2}
            places = (range(i, n - 1) for i in range(n - 2, -1, -1))
        else:
            order = {"0": 0, "1": 1, "2": 2}
            places = (range(i - 1, -1, -1) for i in range(1, n))
        for positions in places:
            for j in positions:
                i, k = w[j], w[j + 1]
                if order[i] <= order[k]:
                    break
                eps = 1 if i + k in ("01", "12", "20") else -1
                a, b = self.cut(h, str(3 - int(i) - int(k)), w[j + 2 :] + w[:j])
                add(x, a, eps)
                add(y, b, eps)
                w = w[:j] + k + i + w[j + 2 :]
        return x, y

    @lru_cache(60000)
    def cut(self, h, missing, w):
        even = (len(w) - 1 - 3 * (h - 1)) % 2 == 0
        x, y = Counter(), Counter()
        for j, ch in enumerate(w):
            if ch != missing:
                continue
            left, right = w[:j], w[j + 1 :]
            lo = max(0, h - 1 - min(content(right)))
            hi = min(h - 1, min(content(left)))
            for i in range(lo, hi + 1):
                a, b = self.trace(i, left)
                c, d = self.trace(h - 1 - i, right)
                if even and (j - i) % 2:
                    # -L(left) M(right) + M(left) L(right) in the native
                    # rule. The second term changes sign on odd exchange.
                    multiply(y, a, d, 2)
                    multiply(y, b, c, 2)
                else:
                    if even:
                        multiply(x, a, c, -2)
                        multiply(y, b, c, -2)
                        multiply(y, a, d, -2)
                    elif (j - i) % 2:
                        multiply(x, a, c, -2)
                        multiply(y, b, c, -2)
                    else:
                        multiply(x, a, c, -2)
                        multiply(y, a, d, -2)
            if even:
                z = self.trace(h - 1, left[::-1] + right)[0]
                add(y, z, 8 * (-1) ** j)
        return clean(x), clean(y)

    def clear(self):
        for f in (self.cut, self.reference, self.reduced, rotate, content):
            f.cache_clear()


def alternating(c, first="", collapse=False):
    """Auxiliary words with nonzero trace, with optional fixed first letter."""
    n = sum(c)
    if c[1] != c[2]:
        return
    if not c[1]:
        if n % 2 == int(collapse) and first not in ("1", "2"):
            yield "0" * n, 2
        return
    for js in combinations(range(n), 2 * c[1]):
        if first and (first == "0") == (0 in js):
            continue
        for start in "12" if first in ("", "0") else first:
            w = ["0"] * n
            u = start
            for j in js:
                w[j] = u
                u = "1" if u == "2" else "2"
            power = sum(js[1::2]) - sum(js[::2]) - c[1] + n * int(start == "2")
            yield "".join(w), (-1) ** power


def triples(w):
    n = len(w)
    return sum((w + w)[i : i + 3] == "000" for i in range(n)) if n >= 3 else 0


def raised(c, i):
    return tuple(v + int(k == int(i)) for k, v in enumerate(c))


def pairs(w):
    """A marked adjacent HH becomes H. Keep the auxiliary sign change."""
    n = len(w)
    start = next((int(i) - 1 for i in w if i != "0"), 0)
    single = count = 0
    for i, ch in enumerate(w):
        if ch != "0":
            start ^= 1
        elif n >= 2 and w[(i + 1) % n] == "0":
            single += (-1) ** start
            count += 1
    # Remove equal and overlapping choices from all ordered pairs.
    double = single * single - count - 2 * triples(w) if n >= 4 else 0
    return single, double


def necklaces(c, odd, fourth=False):
    n = sum(c)
    out = defaultdict(Counter)
    if fourth and n and odd:
        for w, sg in alternating(c, collapse=True):
            out["U3", 2 * n][rotate(w)] += (-1) ** n * sg * pairs(w)[0]
    if n and not odd:
        for w, sg in alternating(c):
            key = rotate(w)
            if fourth:
                out["33", 2 * n][key] += (-1) ** n * sg * pairs(w)[1]
            out["L", 2 * n][key] += (-1) ** (n + 1) * sg
            out["D", 2 * n][key] += (-1) ** (n + 1) * sg * triples(w)
    for i in "012":
        if odd:
            for w, sg in alternating(raised(c, i), i):
                key = rotate(w[1:])
                out["U" + i, 2][key] += (-1) ** n * sg
                out["DU" + i, 2][key] += (-1) ** n * sg * triples(w)
        else:
            if fourth and n:
                for w, sg in alternating(raised(c, i), i, collapse=True):
                    out[i + "3", 2][rotate(w[1:])] += (-1) ** n * sg * pairs(w)[0]
            for j in "012":
                if j < i:
                    continue
                for w, sg in alternating(raised(raised(c, i), j), i):
                    mult = triples(w)
                    for ix in range(1, n + 2):
                        if w[ix] != j:
                            continue
                        q = w[1:ix] + w[ix + 1 :]
                        key = rotate(q) if n else ""
                        out[i + j, 2][key] += (-1) ** n * sg
                        out["D" + i + j, 2][key] += (-1) ** n * sg * mult
    return out


def logs(s, review=False, display=False, fourth=False):
    z = defaultdict(Counter)
    alg = Cuts(review)
    transverse = s if fourth else s + 1
    for h in range({0: 6, 2: 4 + int(fourth), 4: 3}[s]):
        # See CUTS for the cubic row and SEVENTH for the fourth direction.
        axial = s
        if fourth and (h, s) in ((2, 4), (4, 2)):
            axial -= 2
        elif not fourth and (h, s) == (2, 4):
            axial = 0
        for p in range(1 + axial):
            for u in range(transverse + 1):
                for v in range(max(0, u - 2), min(transverse, u + 2) + 1):
                    if p + u + v == 1:
                        continue
                    c = (p + h, u + h, v + h)
                    odd = (p + u + v) % 2
                    for (key, den), ws in necklaces(c, odd, fourth).items():
                        for w, mult in ws.items():
                            if not mult:
                                continue
                            a, b = alg.trace(h, w)
                            if odd:
                                parts = (
                                    (key.replace("U", "L"), a),
                                    (key.replace("U", "M"), b),
                                )
                            else:
                                parts = ((key, a),)
                                if key in ("L", "D"):
                                    parts += (("T" + key, b),)
                            for label, t in parts:
                                for m, d in t.items():
                                    z[label][h, m] += Fraction(mult * d, den)
        if display:
            print(s, h, alg.reduced.cache_info(), alg.cut.cache_info(), flush=True)
    alg.clear()
    return {k: clean(v) for k, v in z.items() if any(v.values())}
