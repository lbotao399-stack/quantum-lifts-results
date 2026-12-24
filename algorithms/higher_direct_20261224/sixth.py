"""Check the sixth differential, its two extra slots and every earlier relation."""

from fractions import Fraction as F
from math import factorial, prod
from cutseries import logs
from series import evaluate
from planes import weights
from shorter import check_colours


def coefficients(d):
    z = d * d + 7 * d + 9
    return {
        (4, ""): F(
            d * (d + 1) * (d + 3) * (3 * d**3 + 59 * d * d + 266 * d + 180), 64 * z
        ),
        (5, ""): -F(3 * d * (d + 1) * (5 * d * d + 35 * d + 36), 32 * z),
        (5, "w"): -F(3 * d * (d + 1), 4),
        (5, "ww"): -F(d * (3 * d + 19), 2),
        (5, "s"): F(d * (d + 1), 16),
        (6, "wwww"): F(24 * (d + 5), d - 1),
        (6, "www"): -F(72, d - 1),
        (6, "wws"): -1,
        (6, "wd"): 1,
    }


def value(d):
    return F(d * (d - 2) * (d + 1) * (d + 9), 240 * (d * d + 7 * d + 9)) * F(
        2 ** (d - 1), factorial(d - 1)
    )


def verify(s, data, ds):
    for d in ds:
        rows = coefficients(d)
        for j, tag in rows:
            defect = len(tag) + tag.count("s") + 2 * tag.count("d")
            assert 2 * j - 8 >= defect
        for k in (0, 1):
            answer = evaluate(6, s, k, 20 + d + 2 * k, 10 + d, rows, data)
            a = value(d)
            expected = (
                {}
                if s
                else (
                    {(): a} if not k else {("T011",): -a / 2, ("K011",): (d + 12) * a}
                )
            )
            assert answer == expected, (s, d, k, len(answer), list(answer.items())[:5])
    print(
        "grade",
        s,
        "log entries",
        sum(map(len, data.values())),
        "checks",
        2 * len(ds),
        flush=True,
    )


def gaussian():
    """Differentiate the Gaussian against det(X)^4 in the original H,E,F basis."""
    from planes import pairing, times_det
    from itertools import product

    det = {(0,) * 9: 1}
    for _ in range(4):
        det = times_det(det, False)

    def average(*factors):
        out = F()
        for monomial in product(*factors):
            for key, c in det.items():
                x = list(key)
                for i, j in monomial:
                    x[i] -= 1
                    x[j] -= 1
                if min(x) < 0:
                    continue
                for i in (0, 3, 6):
                    if x[i] % 2 or x[i + 1] != x[i + 2]:
                        break
                else:
                    powers = [u for i in (0, 3, 6) for u in (x[i] // 2, x[i + 1])]
                    out += (
                        F(-1, 2) ** sum(powers)
                        * c
                        * prod(map(factorial, key))
                        / prod(map(factorial, powers))
                    )
        return out / pairing(4, 0)

    axis = [(i, i) for i in (0, 3, 6)]
    trace = axis + [(i + 1, i + 2) for i in (0, 3, 6)]
    single = [(0, 0), (1, 2)]
    h = average()
    assert h == F(1, 46080)
    assert average(trace) == -12 * h
    assert average(axis) == -4 * h
    assert average(axis, single, single) == -F(8, 3) * average(single, single)
    quad = [
        [average(x, x) / h, average(y, y) / h]
        for x, y in [(trace, axis), (single, axis[:1])]
    ]
    assert quad == [[120, 8], [8, F(8, 5)]]
    assert quad[0][0] * quad[1][1] - quad[0][1] * quad[1][0] == 128
    print("grade four Gaussian", h, "quadratic determinant", 128)


def lower():
    from math import comb
    from planes import convolution

    gaussian()
    for d in range(3, 27):
        A = convolution(0, d + 3, 0)
        B = convolution(2, d + 2, 0)
        assert B[1, 0] == d + 6
        assert B[3, 0] - (d + 6) * A[2, 0] == -(d + 2) * (d * d + 7 * d + 9) // 3
        assert A[2, 0] == comb(d + 3, 2)
        a = coefficients(d)
        assert a[6, "wd"] == -a[6, "wws"] == 1
        assert a[6, "www"] * (d - 1) == -72
        assert value(d) > 0
    print("earlier rows 1 + 5, positive-grade rank 6")


def run():
    lower()
    for review in (False, True):
        print("interleaved traces" if review else "sorted traces", flush=True)
        for s in (0, 2, 4):
            data = logs(s, review)
            verify(s, data, range(3, 18))
    assert value(3) == F(2, 65)
    check_colours(25)
    assert 25 - 2 * (13 - 6) >= 6
    assert weights(23, 13, 6, 1, 6) == (
        130,
        (20, 12, 12, 7, 7, 45),
        (14, 6, 6, 13, 13, 40),
    )
    print("SO 23 level 78", value(3), "SO 25 level 130", -(2**6) * value(3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    run()
