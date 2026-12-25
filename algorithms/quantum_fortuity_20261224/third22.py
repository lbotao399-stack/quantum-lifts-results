"""Level 22. A third differential after multiplication by two scalar traces."""

from fractions import Fraction
from math import lcm

from cayley import collect
from couplings import add, P
from fermat import combination
from leigh import deg, derivative, multiply, normal, split
from ordered18 import opposite
from singlets import rotate
from traces18 import eliminate, flip, integral, modulo, rank
from triangle import one
from words22 import clear, count, groups, project_column, relations

TREE = (4756, 8243, 2385, 158)
FIRST = (15, 13, 0)
SECOND = (4, 1)
STRIDE = 50000
SOURCE = collect([(1, "XX XX XXAXA")])
DRESSED = multiply(P, collect([(1, "XX XX")]))
H = combination([(1, "XL-L+"), (-1, "XL+L-")], check=False)


def total(columns, coefficients):
    z = {}
    for c, x in zip(columns, coefficients, strict=True):
        add(z, x, c)
    return z


def products():
    """Plus-minus curl, differentiating S, H or G respectively."""
    s = combination([(1, "L-L+")], check=False)
    g = combination([(1, "XL-")])
    q = combination([(1, "XL+")])
    for j in range(3):
        z = {}
        for i, v, c in ((1, g, 1), (2, q, -1)):
            u = [s, H, v]
            u[j] = derivative(u[j], i)
            add(z, c, multiply(multiply(*u[:2]), u[2]))
        yield z


def lower_plus(op):
    """Free conformal lowering on divided jets. This is a kinematic check."""
    z = {}
    for w, x in op.items():
        for i, tr in enumerate(w):
            for j, (k, g, h) in enumerate(tr):
                c = deg[k] + g + h - 1
                if not g or not c:
                    continue
                a = tr[:j] + ((k, g - 1, h),) + tr[j + 1 :]
                v, e = normal(w[:i] + (a,) + w[i + 1 :])
                if e:
                    add(z, x * c * e, {v: 1})
    return z


def lowering_test():
    s = combination([(1, "L-L+")], check=False)
    parent = multiply(multiply(s, H), combination([(1, "XL-")]))
    assert parent
    for g, c in zip(products(), (3, 4, 1), strict=True):
        assert lower_plus(g) == {v: x * c for v, x in parent.items()}


def exchange(col):
    z = {}
    for w, c in col.items():
        k, s = normal(
            tuple(
                tuple(((1, 0, 2, 4, 3, 5, 6, 7)[i], g, h) for i, g, h in t) for t in w
            )
        )
        add(z, s * c, {k: 1})
    return z


def pairs(p):
    """The four lowest-row second pairs and one on the next row, with the Y,Z average."""
    if p:
        yield multiply(collect([(1, "XXAXA")]), H), multiply(P, H)
        return
    for swap, x in ((0, "XY YY"), (1, "XX YY"), (1, "XY XY"), (1, "XYXY")):
        yield tuple(
            multiply(exchange(a) if swap else a, collect([(1, x)]))
            for a in (collect([(1, "XXAXA")]), P)
        )


def apply(u, op=split, n=4):
    z = {}
    for v, x in u.items():
        add(z, x, op(v, n, None, 1))
    return z


def earlier_source(n):
    """The explicit first preimage of -P times t^2, using the rational fermion phases."""
    terms = [
        (Fraction(1, 2 * n), "XX XX XA-"),
        (Fraction(2, n), "XX XX X-A"),
        (Fraction(-3, 2), "XX XXXA-"),
        (Fraction(-3, n), "XX XX- XA"),
        (3, "XX XX-XA"),
        (Fraction(-57, 8), "XX XAAL-"),
        (Fraction(-3, 2), "XX XAL-A"),
        (Fraction(-57, 8), "XX XL-AA"),
    ]
    for sign, words in [
        (1, ("XXXAAL-", "XXXL-AA", "XXAAXL-", "XXL-XAA")),
        (-1, ("XXXAL-A", "XAXAXL-")),
    ]:
        terms.extend((Fraction(81 * n * sign, 8), word) for word in words)
    k = combination(terms)
    assert not apply(k, n=n)
    u = multiply(k, combination([(1, "XL+")]))
    v = {}
    for w, x in u.items():
        f, s = flip(w)
        add(v, x * s, {f: 1})
    return add(u, -1, v)


def earlier_target(w):
    pivots = w.interval(2, 2, 0)
    z = w.index(2, project_column(DRESSED, 2))
    assert gain(pivots, [z]) == 1
    for n in (4, 8):
        v = earlier_source(n)
        assert not apply(v, n=n) and not rotate(v, True)
        residual = add(apply(v, one, n), 1, DRESSED)
        weighted = {k: c * Fraction(n, 4) ** len(k) for k, c in residual.items()}
        assert not gain(pivots, [w.index(2, project_column(weighted, 2))])


def variation(v, p, n, sign=1):
    return {
        k: x * Fraction(n, 4) ** (len(k) - len(v) - 1)
        for k, x in project_column(one(v, n, None, 1), p + 1, sign).items()
    }


def affine(u, p, sign=1):
    a, b = {}, {}
    assert not apply(u)
    for v, x in u.items():
        add(a, x, variation(v, p, 4, sign))
        add(b, x, variation(v, p, 8, sign))
    return a, add(b, -1, a)


def change(a, b, t):
    return add(dict(a), t, b) if t else a


def parameter(n):
    return (Fraction(1, n * n) - Fraction(1, 16)) / (Fraction(1, 64) - Fraction(1, 16))


def gain(pivots, cols):
    return rank(modulo(pivots, [integral(z) for z in cols]))


class Window:
    def __init__(self, sign=1):
        self.sign = sign
        self.tree = TREE if sign == 1 else (4678, 8003, 2063, 0)
        self.first_ranks = FIRST if sign == 1 else (16, 13, 0)
        self.second_ranks = SECOND if sign == 1 else (4, 0)
        self.indices = [{} for _ in range(4)]
        self.matrix = {}
        for p in (3, 2, 1, 0):
            mat = []
            for words in groups(p, 9 - p, sign):
                for v in words:
                    # A direct operation of order >=2 needs at least six slots on a triple,
                    # or nine on a quadruple. Check every source, including corrections.
                    sizes = sorted((deg[i] for tr in v for i, g, h in tr), reverse=True)
                    assert sum(sizes[:3]) < 6 and sum(sizes[:4]) < 9
                    z = self.index(p, project_column(split(v, 4, None, 1), p, sign))
                    a = b = {}
                    if p < 3:
                        a = self.index(p + 1, variation(v, p, 4, sign))
                        b = add(self.index(p + 1, variation(v, p, 8, sign)), -1, a)
                    mat.append((v, z, a, b))
                clear()
            mat.sort(key=lambda x: (len(x[1]), len(x[2]), len(x[3]), x[0]))
            assert len(mat) == count(9 - p, p, 10, sign)
            self.matrix[p] = mat
        self.goals = [self.index(3, project_column(v, 3, sign)) for v in products()]
        self.third = total(self.goals, (12, -11, 8))
        self.translation = total(self.goals, (1, 1, 1))
        self.ph = total(self.goals, (-1, 0, 3))
        print(
            "Projected cochain inputs and outputs",
            [(len(self.matrix[p]), count(10 - p, p, 10, sign)) for p in range(4)],
            flush=True,
        )

    def index(self, p, col):
        d = self.indices[p]
        out = {d.setdefault(k, p * STRIDE + len(d)): x for k, x in col.items()}
        assert len(d) < STRIDE
        return out

    def append(self, pivots, p, t, top):
        for v, z, a, b in self.matrix[p]:
            c = {} if p == top else b if t is None else change(a, b, t)
            eliminate(pivots, integral(z | c))

    def interval(self, lo, hi, t):
        pivots = {}
        for p in range(hi, lo - 1, -1):
            self.append(pivots, p, t, hi)
        return pivots

    def first(self):
        for p, r in enumerate(self.tree):
            assert len(self.interval(p, p, 0)) == r
        for p, r in enumerate(self.first_ranks):
            # The variable part is zero modulo the split on every tree kernel.
            assert len(self.interval(p, p + 1, None)) == self.tree[p] + self.tree[p + 1]
            assert (
                len(self.interval(p, p + 1, 0)) == self.tree[p] + self.tree[p + 1] + r
            )
        print("Tree and first ranks", self.tree, self.first_ranks, flush=True)

    def second(self):
        for p in (1, 0) if self.sign == 1 else (0,):
            src, tgt = [], []
            for u, z in pairs(p):
                a, b = affine(u, p, self.sign)
                src.append((self.index(p + 1, a), self.index(p + 1, b)))
                tgt.append(self.index(p + 2, project_column(z, p + 2, self.sign)))
            assert len(tgt) == self.second_ranks[p]
            if p == 1:
                assert self.ph == tgt[0]
            for t in (0, 1, -1):
                pivots = self.interval(p + 1, p + 2, t)
                assert gain(pivots, tgt) == len(tgt)
                for (a, b), z in zip(src, tgt, strict=True):
                    test = add(dict(change(a, b, t)), -Fraction(16, 3), z)
                    assert not gain(pivots, [test])
                self.append(pivots, p, t, p + 2)
                assert (
                    len(pivots)
                    == sum(self.tree[p : p + 3])
                    + sum(self.first_ranks[p : p + 2])
                    + self.second_ranks[p]
                )
        print(
            "Second ranks",
            self.second_ranks,
            "on the two three-row intervals",
            flush=True,
        )

    def correct(self):
        """Solve both universal identities as polynomial equations, with constant pivot matrix."""
        pivots = {}
        columns = []
        for p in (3, 2, 1):
            for v, z, a, b in self.matrix[p]:
                if any(k not in (0, 3, 7) for word in v for k, g, h in word):
                    continue
                j = len(columns)
                d = z | a
                columns.append((p, d, b))
                eliminate(
                    pivots, integral(d), {j: lcm(*(x.denominator for x in d.values()))}
                )
        assert len(pivots) == 568
        a, b = affine(SOURCE, 0)
        c = self.index(2, project_column(DRESSED, 2))
        assert gain(self.interval(2, 2, 0), [c]) == 1
        assert not gain(self.interval(1, 2, 0), [c])
        for r, corr, k, degree in [
            (self.index(1, a), self.index(1, b), 96, 3),
            (c, {}, 18, 2),
        ]:
            add(r, k, self.third)
            sizes = []
            for _ in range(degree + 1):
                w = opposite(pivots, r)
                check = dict(r)
                r, corr = dict(corr), {}
                for j, x in w.items():
                    p, u, v = columns[j]
                    add(check, x, u)
                    add(r, x, v)
                assert not check
                sizes.append(len(w))
            assert not r
            print("Polynomial corrections for coefficient", -k, "sizes", sizes)

    def last(self):
        """Multiplicity of the last spin singlet, including all incoming and outgoing splits."""

        def singlet(w):
            z = {w: 1}
            return add(z, Fraction(-1, 6), rotate(rotate(z, True), False))

        def projected(words):
            return [singlet(w) for group in words for w in group]

        y = projected(groups(3, 7))
        x = projected(groups(3, 6))
        assert len(x) == 403 and len(y) == 190
        dims = [
            rank([integral(project_column(v, 3)) for v in c])
            for c in (y, [apply(u) for u in y], [apply(u) for u in x])
        ]
        assert dims == [86, 11, 72]
        for g in products():
            assert not apply(g) and not rotate(g, True)
        assert gain(self.interval(3, 3, 0), self.goals) == 3
        assert gain(self.interval(1, 3, 0), self.goals) == 2
        assert gain(self.interval(1, 3, 0), [self.third, self.translation]) == 2
        print("Last singlets, outgoing and incoming", dims, "cohomology", 86 - 11 - 72)
        clear()

    def full(self):
        """The third map has degree at most six on the spanning family in THIRD.md."""
        ranks = []
        for t in (0, 1, -1, 2, -2, 3, -3):
            pivots = self.interval(0, 3, t)
            assert gain(pivots, [self.third]) == 0
            assert gain(pivots, [self.translation]) == 1
            ranks.append(len(pivots))
        assert ranks == [sum(TREE) + sum(FIRST) + sum(SECOND) + 1] * 7
        print("Full ranks at the seven interpolation points", ranks, flush=True)

    def finite(self, n, p):
        """Only the first row of this interval can require nonzero identity columns."""
        assert all(count(10 - j, j, n) == count(10 - j, j, 10) for j in range(p + 1, 4))
        t = parameter(n)
        pivots = self.interval(p, 3, t)
        rel = {}
        length = 10 - p
        expected = count(length, p, 10) - count(length, p, n)
        for z in relations(p, length, n):
            col = integral(
                self.index(p, {k: c * Fraction(n, 4) ** len(k) for k, c in z.items()})
            )
            if eliminate(rel, col) is None:
                eliminate(pivots, col)
            if len(rel) == expected:
                break
        assert len(rel) == expected
        result = (
            len(rel),
            len(pivots),
            gain(pivots, self.goals),
            gain(pivots, [self.ph]),
            gain(pivots, [self.third]),
            gain(pivots, [self.translation]),
        )
        assert (
            result
            == {
                6: (14, 2557, 2, 1, 1, 0),
                7: (53, 10832, 1, 0, 0, 1),
                8: (7, 10807, 2, 0, 1, 1),
            }[n]
        )
        print(
            "Colour",
            n,
            "from row",
            p,
            "identities, rank, triple, PH, third, derivative",
            result,
            flush=True,
        )
        clear()


def main():
    lowering_test()
    w = Window()
    earlier_target(w)
    w.correct()
    w.last()
    w.first()
    w.second()
    for n in (6, 7, 8):
        w.finite(n, 2 if n == 6 else 1)
    w.full()


if __name__ == "__main__":
    main()
