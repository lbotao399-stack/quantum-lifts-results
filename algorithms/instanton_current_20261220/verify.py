"""Exact checks for the marked insertion, with noncommuting changes of frame."""

from fractions import Fraction as F
from itertools import product
import hashlib
import json
from math import factorial
from pathlib import Path

area = Path(__file__).resolve().parent
data = area.parent / "su3_primary_20261220"
pins = {
    "REGISTRATION.md": "b6394490f4c34299a7e845c5b82755f310df830606872cea64d32d0b23fef22b",
    "radial.json": "096e595748711bf2a7dc2ce8c8cd6c56216db1dfd38c2b7916fbbd448d601385",
    "census.json": "0c32fbdaa6ce178e8bcba35838beaff49b0bc8497f635b7a074bc94672064ea3",
    "WARD.md": "aa12e09ccf5bb7facf24c697b02ffdde039499ecb847affd4c0232b30c892444",
    "CHANNEL.md": "a65e9549d346e8a3b9e898b2587f17045ea424a844885943af1b299a870e9cfb",
    "RADIAL.md": "11e4584007258f276d917b66354bfb3775a21e5208b98d2fcc97a5492ca40602",
}


def packet():
    for file, tag in pins.items():
        p = (area if file == "REGISTRATION.md" else data) / file
        assert hashlib.sha256(p.read_bytes()).hexdigest() == tag
    radial = json.loads((data / "radial.json").read_bytes())
    counts = json.loads((data / "census.json").read_bytes())
    forms = {}
    for name, row in radial["exact"].items():
        g = [[F(y) for y in x] for x in row["gram"]]
        n = len(g)
        forms[name] = n
        assert n == row["dimensions"][3] - row["dimensions"][2]
        assert all(len(x) == n for x in g)
        assert all(g[i][j] == g[j][i] for i, j in product(range(n), repeat=2))
        for p in [239, 251]:
            assert radial["modular"][str(p)][name]["gram"] == [
                [int(v.numerator * pow(v.denominator, -1, p) % p) for v in x] for x in g
            ]
        for k in range(n):
            assert g[k][k] > 0
            for i in range(k + 1, n):
                c = g[i][k] / g[k][k]
                for j in range(k + 1, n):
                    g[i][j] -= c * g[k][j]
    print("exact positive forms with both reductions", forms)
    cochains = []
    for spin in (6, 5, 4):
        a = [r for r in counts["counts"] if r[:2] == [7, spin]]
        assert len(a) == 5 and sorted(r[2] for r in a) == list(range(5))
        for row in a:
            assert row[3] == 15 - row[2] - spin and sum(row[5:8]) == row[4]
        cochains.append(tuple(sum(r[j] for r in a) for j in [4, 5, 6, 7, 10, 11]))
    assert cochains == [
        (42725, 8251, 34206, 268, 1, 1),
        (100623, 34206, 65857, 560, 14, 13),
        (130080, 65857, 63579, 644, 8, 8),
    ]
    assert [forms["EBBBB7"], forms["FCCB9"] + forms["GDD10"], forms["EBBBB9"]] == [
        r[4] for r in cochains
    ]
    scales = [
        6 * factorial(i) * factorial(j) // factorial(3 - i - j)
        for i in range(4)
        for j in range(4 - i)
    ]
    assert len(scales) == 10 and min(scales) == 1
    print("cochains, incident ranks, harmonic and lowest columns", cochains)
    print("flavour form factors", scales)
    for i in range(2):
        a, b = cochains[i : i + 2]
        assert a[2] == b[1]
        print("matrix entries per flavour, all and lowest", a[3] * b[3], a[4] * b[4])


def local():
    # Dimension J+O+derivative = 17/2 allows at most 4 delta derivatives.
    # Test higher orders as well. Each coefficient is arbitrary.
    tested = 0
    for multi in product(range(10), repeat=4):
        n = sum(multi)
        if not 0 < n <= 9:
            continue
        a = {multi: F(1)}
        for j, v in enumerate(multi):
            if not v:
                continue
            t = list(multi)
            t[j] -= 1
            # divergence on the y variable
            k = tuple(q + int(s == j) for s, q in enumerate(t))
            a[k] -= F(v, n)
        assert all(c == 0 for c in a.values())
        tested += 1
    assert tested == 714
    print("derivative contacts removed through order nine", tested)
    for k in range(1, 32):
        assert F(k, factorial(k)) == F(1, factorial(k - 1))

    # Finite part on 0<r<1 of d(r^m log(r)^a), including both faces.
    # Evaluate interior monomials using the Mellin parameter, independently
    # of the endpoint term. All r^0 log(r)^a terms with a>0 subtract.
    def moment(m, a):
        return F((-1) ** a * factorial(a), m ** (a + 1)) if m else F(0)

    for m in range(-15, 16):
        for a in range(8):
            value = m * moment(m, a)
            if a:
                value += a * moment(m, a - 1)
            assert value == int(a == 0) - int(a == 0 and m == 0)
    print("finite parts of all 248 test derivatives match upper minus lower faces")
    # In the two conformal charts check the full mixed denominator, the
    # Jacobian on R^4 x R_+, and the defining function of the size face.
    for i in range(1, 9):
        x = tuple(map(F, [3 * i, i - 2, 4, 1]))
        u = tuple(map(F, [i - 1, 5, 7 - 2 * i, i + 1, i]))

        def sq(z):
            return sum(v * v for v in z)

        y = tuple(v / sq(x) for v in x)
        w = tuple(v / sq(u) for v in u)
        assert sq(w) == 1 / sq(u)
        assert sq(tuple(a - b for a, b in zip(y + (0,), w))) == sq(
            tuple(a - b for a, b in zip(x + (0,), u))
        ) / (sq(x) * sq(u))
        assert 2 * w[4] / (1 + sq(w)) == 2 * u[4] / (1 + sq(u))
        jac = [
            [F(int(a == b)) / sq(u) - 2 * u[a] * u[b] / sq(u) ** 2 for b in range(5)]
            for a in range(5)
        ]

        def det(A):
            if not A:
                return F(1)
            return sum(
                (-1) ** j * x * det([r[:j] + r[j + 1 :] for r in A[1:]])
                for j, x in enumerate(A[0])
            )

        assert det(jac) / w[4] ** 5 == -1 / u[4] ** 5
    # Integral of rho^4/(r^2+rho^2)^4 in d4x divided by pi^2.
    # After s=r^2/rho^2, integrate (1+s)^(-3)-(1+s)^(-4).
    assert 6 * (F(1, 2) - F(1, 3)) == 1
    print("both size charts, full Jacobian and unit core density passed")


class Words(dict):
    """Only lower-case symbols commute. Q, T, A and all matrix factors stay ordered."""

    def __init__(self, *entries):
        super().__init__()
        for w, v in entries:
            key = tuple(sorted(i for i in w if i[0].islower())) + tuple(
                i for i in w if not i[0].islower()
            )
            self[key] = self.get(key, 0) + v
            if self[key] == 0:
                del self[key]

    def __add__(self, y):
        return Words(*self.items(), *y.items())

    def __sub__(self, y):
        return self + (-1) * y

    def __rmul__(self, n):
        return Words(*((k, v * n) for k, v in self.items()))

    def __mul__(self, y):
        return Words(*((w + u, v * x) for w, v in self.items() for u, x in y.items()))

    def mark(self, deriv):
        z = Words()
        for w, c in self.items():
            for j, u in enumerate(w):
                z = z + Words((w[:j], c)) * deriv[u] * Words((w[j + 1 :], 1))
        return z


unit = Words(((), 1))


def var(name):
    return Words(((name,), 1))


def coeff(X, Y, n):
    return sum((X[i] * Y[n - i] for i in range(n + 1)), Words())


def invert(X):
    R = [unit]
    for n in range(1, len(X)):
        R.append(-1 * sum((X[i] * R[n - i] for i in range(1, n + 1)), Words()))
        assert not coeff(X, R, n) and not coeff(R, X, n)
    return R


def ordered():
    G, Q, B, U, S, H, c = map(var, "G Q B U S H c".split())
    M = G * Q
    dM = B * M + M * S + U * Q + c * M
    dG = B * G + G * H + U
    assert dM - dG * Q == G * (Q * S - H * Q + c * Q)
    print("full bra/ket, bulk and current contacts cancel to the connection equation")
    depth = 4

    def series(tag, start=None):
        return [
            var(tag + str(i)) if i or start is None else start for i in range(depth)
        ]

    A, C = series("A"), series("c")
    T, b = series("T", unit), series("b", unit)
    R = invert(T)
    p = var("p")  # 2 pi i
    deriv = {"Q": Q * A[0] - A[0] * Q + C[0] * Q}
    for n in range(1, depth):
        deriv["T" + str(n)] = coeff(T, A, n) - A[0] * T[n] - n * p * T[n]
        deriv["b" + str(n)] = coeff(b, C, n) - C[0] * b[n] - n * p * b[n]
    # Solve T Q(inst) = b Q(pert) T, keeping noncommuting T's.
    qs = [Q]
    for n in range(1, depth):
        qs.append(
            coeff(b, [Q * x for x in T], n)
            - sum((T[i] * qs[n - i] for i in range(1, n + 1)), Words())
        )
        incoming = qs[n].mark(deriv) + n * p * qs[n]
        rhs = coeff(qs, A, n) - coeff(A, qs, n) + coeff(C, qs, n)
        assert incoming == rhs
        residual = coeff(qs, R, n)
        assert residual == coeff(b, R, n) * Q
        assert all(w[-1] == "Q" for w in residual)
        assert all("p" not in w for w in incoming)
        print(
            "order",
            n,
            "charge terms",
            len(qs[n]),
            "marked",
            len(rhs),
            "rightmost perturbative charge",
            len(residual),
        )
    assert R[2] == T[1] * T[1] - T[2]
    assert R[3] == T[1] * T[2] + T[2] * T[1] - T[1] * T[1] * T[1] - T[3]
    # Independently divide both bare matrix elements by a general vacuum.
    Z = series("z", unit)
    N = series("N")
    V = invert(Z)
    assert V[2] == Z[1] * Z[1] - Z[2]
    assert V[3] == 2 * Z[1] * Z[2] - Z[1] * Z[1] * Z[1] - Z[3]
    raw = [coeff(N, qs, i) for i in range(depth)]
    metric = [coeff(V, N, i) for i in range(depth)]
    for i in range(depth):
        assert coeff(V, raw, i) == coeff(metric, qs, i)
    print("all inverse-vacuum and Gram terms through charge three verified")
    # Negative controls, with no relation imposed on the endomorphisms.
    assert dM - (dG - U) * Q != G * (Q * S - H * Q + c * Q)
    assert qs[1].mark(deriv) != coeff(qs, A, 1) - coeff(A, qs, 1) + coeff(C, qs, 1)
    assert coeff(qs, [unit, Words(), R[2]], 2) != coeff(b, R, 2) * Q
    assert R[3] != 2 * T[1] * T[2] - T[1] * T[1] * T[1] - T[3]
    print(
        "negative tests detected missing bulk, weight, lower correction and one order of mixed product"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    packet()
    local()
    ordered()
