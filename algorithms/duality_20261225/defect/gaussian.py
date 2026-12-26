"""Ball integration for the independent line calculation."""

from math import comb, isqrt
from flint import acb, arb, acb_poly

imag_unit = acb(0, 1)
X = acb_poly([0, 1])
ORDER = 32
AXIS = 64
LAST = 64


def doublefacts(k):
    ret = [arb(1), arb(0)]
    for j in range(2, k + 1):
        ret.append((j - 1) * ret[-2])
    return ret


def pair(p, q):
    return sum((x * q[j] for j, x in enumerate(p)), acb(0))


def errors(x):
    return arb(0, x.abs_upper())


class Gaussian:
    def __init__(self, Y, D):
        self.Y = Y
        assert Y >= 1
        self.d = D
        self.m = [
            x / (2 * Y) ** (j // 2)
            for j, x in enumerate(doublefacts(2 * D + ORDER + 2))
        ]
        self.zeta = {}

    def moment(self, p):
        assert p.degree() < len(self.m)
        return pair(p, self.m)

    def inverse(self, p, c, sign, square):
        """Unshifted expectation of p(x)/(c+i sign x)^power."""
        sgn = 1 if c.real > 0 else -1
        assert sgn * c.real > 0
        r = self.Y.sqrt()
        a = (
            sgn
            * (arb.pi() * self.Y).sqrt()
            * (self.Y * c * c).exp()
            * (sgn * r * c).erfc()
        )
        b = 2 * self.Y * (1 - c * a)
        first = [a]
        second = [b]
        for j in range(2 * self.d):
            b = -imag_unit * sign * (a - c * b)
            a = -imag_unit * sign * (self.m[j] - c * a)
            first.append(a)
            second.append(b)
        assert p.degree() <= 2 * self.d
        return pair(p, second if square else first)

    def norm(self, p, c, k=0):
        """E sum |p_i| |x|^i (|x|+c)^k."""
        assert p.degree() + k < len(self.m) - 1

        def bound(j):
            if j % 2 == 0:
                return self.m[j]
            return (self.m[j - 1] + self.m[j + 1]) / 2

        return sum(
            abs(a)
            * sum(
                comb(k, index) * c ** (k - index) * bound(j + index)
                for index in range(k + 1)
            )
            for j, a in enumerate(p)
        )

    def tail(self, p, c, sign, power, offset):
        """Sum (h+c+i sign x)^-2/h^(power-2), h=AXIS+offset, ..."""
        assert abs(c.real) < (AXIS + offset) / 2
        key = (power, offset == 1)
        if key not in self.zeta:
            self.zeta[key] = [
                arb(power + k).zeta(arb(AXIS) + offset) if power + k > 1 else 0
                for k in range(ORDER + 1)
            ]
        zeta = self.zeta[key]
        term = p
        v = acb(0)
        for k in range(ORDER):
            v += (k + 1) * zeta[k] * self.moment(term)
            term = term * (-c - imag_unit * sign * X)
        rem = (2 * ORDER + 4) * zeta[-1] * self.norm(p, abs(c).abs_upper(), ORDER)
        return v + acb(errors(rem), errors(rem))

    def axis(self, p, mu, n, b):
        """Both pole determinants, and b elementary equator factors."""
        assert n in (0, 1, 2, 3) and b >= n and (b - n) % 2 == 0 and (n != 2 or b == 2)
        assert abs(mu) < 4
        pole = 4 * sum(arb(1) / j for j in range(1, AXIS + 1)) * self.moment(p)
        eq = acb(0)
        for sign in (-1, 1):
            for delta in (-1, 1):
                shift = -sign * delta * n
                c = arb(shift) / 2 + imag_unit * sign * mu
                for h in range(1, AXIS + 1):
                    if 2 * h + shift == 0:
                        continue
                    pole -= h * self.inverse(p, h + c, sign, True)
                pole -= self.tail(p, c, sign, 1, 1)
            if b:
                half = arb(n % 2) / 2
                c = imag_unit * sign * mu
                for h in range(1, AXIS + 1):
                    eq += b * self.inverse(p, h - half + c, sign, True)
                eq += b * self.tail(p, c, sign, 2, 1 - half)
        if n == 0 and b:
            assert mu == 0 and 0 in p[0] and 0 in p[1]
            eq -= b * self.moment(p.right_shift(2))
        return pole, eq

    def inst(self, coeff, mu, n, phase):
        """Both instanton poles via the unsymmetrized W(p) expression."""
        z = X + acb(mu, arb(n) / 2)
        zbar = X + acb(mu, -arb(n) / 2)
        rows = {}
        for (j, k), a in coeff.items():
            rows[j] = rows.get(j, 0) + a * zbar**k
        terms = []
        for p in range(1, isqrt(LAST) + 1):
            for sign in (-1, 1):
                t = z - 2 * imag_unit * (sign * p)
                w = z * sum(t ** (j - 1) * r for j, r in rows.items())
                wp = z * sum(
                    (-2 * imag_unit * sign) * (j - 1) * t ** (j - 2) * r
                    for j, r in rows.items()
                    if j > 1
                )
                for q in range(p, LAST // p + 1):
                    h = p + q
                    d = q - p
                    c = h - sign * arb(n) / 2 + imag_unit * sign * mu
                    k = p * q
                    u = self.inverse(w, c, sign, False)
                    if d:
                        v = self.inverse(wp, c, sign, False)
                        u = (
                            8 * k * u / (h * h)
                            - 2 * d * p * v / h
                            - 2 * d * d * self.inverse(w, c, sign, True) / h
                        )
                    terms.append(u * phase**k)
        # p=q: 8pq/h^2 divided by 2 equals 1
        C = abs(mu) + arb(n) / 2 + 2
        L = sum(abs(a) * self.norm(X**0, C, j + k) for (j, k), a in coeff.items())
        # Uniform bound on both hemispheres and all pairs
        start = LAST + 1
        a = self.d + 3
        assert abs(phase) < arb("0.14")
        ratio = arb("0.14") * (arb(start + 1) / start) ** a
        assert ratio < 1
        bound = (
            4
            * (64 + 16 * self.d)
            * 2**self.d
            * L
            * start**a
            * abs(phase) ** start
            / (1 - ratio)
        )
        return 2 * sum(terms).real + errors(bound)
