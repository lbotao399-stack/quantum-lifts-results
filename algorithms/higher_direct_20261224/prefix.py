"""Moments of the axial pencil, including the quintic and the second cubic derivative."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product, permutations
from math import factorial as fac
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ORTHOGONAL = HERE.parent / "orthogonal_descent_20261219"
sys.path.insert(0, str(ORTHOGONAL))
import axial_tests as ax  # noqa: E402


def triples(n):
    return [
        "%d%d%d" % (i, j, n - i - j) for i in range(n + 1) for j in range(n - i + 1)
    ]


def requests():
    # Entries give the degrees of the symmetric moments, the largest cut
    # order, the largest order for the reversal term, and the shift degree.
    for sizes, hi, rev, shifts in [
        ((), 7, 7, 2),
        ((2,), 7, 7, 2),
        ((2, 2), 7, 5, 2),
        ((2, 2, 2), 5, 3, 2),
        ((2, 2, 2, 2), 3, -1, 0),
        ((4,), 5, 3, 2),
        ((2, 4), 3, -1, 0),
        ((3,), 3, -1, 1),
        ((3, 3), 3, -1, 0),
    ]:
        for labs in product(*map(triples, sizes)):
            if any(
                s == t and i > j for s, t, i, j in zip(sizes, sizes[1:], labs, labs[1:])
            ):
                continue
            bal = abs(sum(int(a[1]) - int(a[2]) for a in labs))
            if bal > shifts:
                continue
            # An uncompensated transverse count requires another mixed
            # moment. A single ordinary log is balanced on its own.
            peak = (
                hi
                if not bal
                else min(
                    hi, {(2,): 5, (2, 2): 3, (2, 2, 2): 3, (4,): 3, (3,): 3}[sizes]
                )
            )
            if any(sum(int(a[j]) for a in labs) > 6 for j in range(3)):
                continue
            yield f"{peak} {rev if not bal else -1} {shifts} {''.join(labs) or '-'}"


def compile_source(src, exe):
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-std=c++17",
            "-O3",
            "-fsanitize=signed-integer-overflow",
            "-fno-sanitize-recover=signed-integer-overflow",
            str(src),
            "-o",
            str(exe),
        ],
        check=True,
    )


def raw(inputs=None):
    if inputs is None:
        inputs = list(requests())
    with TemporaryDirectory() as temp:
        exe = Path(temp) / "prefix"
        compile_source(HERE / "prefix.cpp", exe)
        return subprocess.check_output(
            [str(exe)], input="\n".join(inputs) + "\n", text=True
        )


def arithmetic(H, W):
    # W is twice the weight in the text. The upstream pairing multiplies
    # exterior labels with order L,M. No two odd pairs can occur at W<=10.
    assert W <= 10

    def times(a, b):
        if isinstance(a, (int, F)):
            a = {ax.zero: a}
        if isinstance(b, (int, F)):
            b = {ax.zero: b}
        c = Counter()
        for (j, x), v in a.items():
            if not v:
                continue
            f = ax.weight(x)
            for (i, y), w in b.items():
                if i + j > H or not w or ax.weight(y) + f > W:
                    continue
                t, u = ax.pair(x, y, W)
                if u:
                    c[i + j, t] += u * v * w
        return {k: v for k, v in c.items() if v}

    def mul(*factors):
        r = 1
        for t in factors:
            r = times(r, t)
        return r

    def det(C, ids):
        return ax.plus(
            *(
                mul(ax.sgn(p), *(C[i, j] for i, j in zip(ids, p)))
                for p in permutations(ids)
            )
        )

    def powers(x, n):
        a = [{ax.zero: 1}]
        for _ in range(n):
            a.append(times(a[-1], x))
        return a

    return mul, det, powers


def logdata(data, N, H, W):
    """Differentiate the K moments, restoring the empty ordinary trace N."""
    mlogs = defaultdict(Counter)

    def add(name, j, m, z):
        if z and ax.weight(m) <= W:
            mlogs[name][j, m] += z

    for line in data.splitlines():
        h, mon, name, k, w = line.split()
        j = int(h)
        if j > H:
            continue
        m = [] if mon == "-" else [mon[i : i + 3] for i in range(0, len(mon), 3)]
        k, w = F(k), F(w)
        g = [x for x in m if len(ax.seq(x)) % 2]
        b = tuple("K" + a for a in m if len(ax.seq(a)) % 2 == 0)
        d = len(m)
        q = j + sum(int(a[0]) for a in m)
        n = 3 * j + sum(len(ax.seq(a)) for a in m)
        if not g:
            if name == "44":
                name = "33"
            key = tuple(sorted(b))
            add(name, j, key, k)
            if name in ["L", "D", "DD", "V"]:
                add("T" + name, j, key, N * (j + 1 - d) * k + w)
                deg = {"L": 0, "D": 1, "DD": 2, "V": 2}[name]
                a = name if name != "L" else ""
                add(a + "J", j, key, (q - 3 * deg + int(a == "V")) * k)
                add(a + "G", j, key, -(n - 2 * deg) * k)
                for i, x in enumerate(m):
                    t = tuple(sorted(b[:i] + b[i + 1 :] + ("T" + x,)))
                    add("T" + name, j, t, k)
        if len(g) == 1 and name[0] in "abcv":
            for T in "LM":
                i = name[1:] or "3"
                add(
                    {"a": "", "b": "D", "c": "DD", "v": "V"}[name[0]] + T + i,
                    j,
                    tuple(sorted(b + (T + g[0],))),
                    k,
                )
        if len(g) == 2 and name in ["L", "D", "DD", "V"]:
            for i, t in enumerate(g):
                add("T" + name, j, tuple(sorted(b + ("L" + t, "M" + g[1 - i]))), -k)
    mlogs["G"][0, ()] = 1
    return defaultdict(
        dict, {t: {k: v for k, v in p.items() if v} for t, p in mlogs.items()}
    )


def derive(log, H, W):
    """Three- and four-direction determinants, with all product derivatives."""
    plus = ax.plus
    mul, det, powers = arithmetic(H, W)
    logs = {}
    for di in ["", "D", "DD", "V"]:
        u = {}
        terms = [(di, "", 1), ("", di, 1)] if di else [("", "", 1)]
        if di == "DD":
            terms.append(("D", "D", 2))
        for i, j in product(
            (range(5) if not di else range(4) if di == "D" else range(3)), repeat=2
        ):
            t = str(min(i, j)) + str(max(i, j))
            u[i, j] = plus(
                log[di + t],
                *(
                    mul(-k, log[b + "L" + str(i)], log[c + "M" + str(j)])
                    for b, c, k in terms
                ),
            )
        logs[di] = u
    # The elementary scalar Gaussian is taken in ax.project.
    E = 1
    H0 = {k: v for k, v in log["TL"].items() if k[0] or ax.weight(k[1])}
    for i, v in enumerate(powers(H0, H + W // 4)[1:], 1):
        E = plus(E, mul(v, F(1, fac(i))))
    c3 = det(logs[""], range(3))
    c4 = det(logs[""], range(4))

    def mixed(last, other):
        # Border the first three shifts by different plus and minus paths.
        return ax.plus(
            *(
                mul(ax.sgn(p), *(logs[""][i, j] for i, j in zip([0, 1, 2, last], p)))
                for p in permutations([0, 1, 2, other])
            )
        )

    c43 = mixed(4, 3)
    c34 = mixed(3, 4)
    c4d = plus(
        *(
            det(
                {
                    (i, j): logs["D" if i == r else ""][i, j]
                    for i, j in product(range(4), repeat=2)
                },
                range(4),
            )
            for r in range(4)
        )
    )

    def linear(di):
        return plus(
            *(
                det(
                    {
                        (i, j): logs[di if i == r else ""][i, j]
                        for i, j in product(range(3), repeat=2)
                    },
                    range(3),
                )
                for r in range(3)
            )
        )

    c3d = linear("D")
    c3v = linear("V")
    c3dd = plus(
        linear("DD"),
        *(
            mul(
                2,
                det(
                    {
                        (i, j): logs["" if i == r else "D"][i, j]
                        for i, j in product(range(3), repeat=2)
                    },
                    range(3),
                ),
            )
            for r in range(3)
        ),
    )
    P = mul(E, c3)
    Ps = mul(E, plus(c3d, mul(c3, log["TD"])))
    Pss = mul(
        E,
        plus(
            c3dd,
            mul(2, c3d, log["TD"]),
            mul(c3, plus(log["TDD"], mul(log["TD"], log["TD"]))),
        ),
    )
    Pv = mul(E, plus(c3v, mul(c3, log["TV"])))
    Pa = mul(E, c4)

    @cache
    def pw(m, kind):
        return 1 if not m else ({} if m < 0 else mul(log[kind], pw(m - 1, kind)))

    @cache
    def weight(k, m):
        return mul(pw(k, "J"), pw(m, "G"))

    def row(j, sig, p):
        k = sig.count("w")
        m = p - 3 - j - k - sum(sig.count(r) for r in "aidqo") - sig.count("z")
        assert m >= 0
        wt = weight(k, m)
        # g is the scalar spectator, o the product of two odd spectators.
        if "g" in sig or "o" in sig:
            u = mul(E, det(logs[""], range(1, 3)))
            if "o" in sig:
                return mul(wt, u)
            return mul(wt, plus(mul(-2, u), mul({(0, ("T200",)): 1}, P)))
        # i,j are the plus and minus quartic directions. The singlet
        # projection of the unequal pair is (ib+aj)/2.
        if "ib" in sig:
            return mul(wt, E, c43)
        if "aj" in sig:
            return mul(wt, E, c34)
        if "ab" in sig:
            if "s" in sig:
                return plus(
                    mul(wt, E, c4d),
                    mul(wt, Pa, log["TD"]),
                    mul(k, log["DJ"], weight(k - 1, m), Pa),
                    mul(m, log["DG"], weight(k, m - 1), Pa),
                )
            if "d" in sig:
                return mul(wt, Pa, log["D"])
            return mul(wt, Pa)
        if "q" in sig:
            return mul(wt, log["V"], P)
        if "sd" in sig:
            return plus(
                mul(wt, plus(mul(log["DD"], P), mul(log["D"], Ps))),
                mul(m, log["DG"], weight(k, m - 1), log["D"], P),
                mul(k, log["DJ"], weight(k - 1, m), log["D"], P),
            )
        if "dd" in sig:
            # Two identical mixed cubic paths use an ordinary coefficient.
            return mul(F(1, 2), wt, log["D"], log["D"], P)
        if "d" in sig:
            return mul(wt, log["D"], P)
        if "v" in sig or "s" in sig:
            path = "V" if "v" in sig else "D"
            dw = plus(
                mul(k, log[path + "J"], weight(k - 1, m)),
                mul(m, log[path + "G"], weight(k, m - 1)),
            )
            if "ss" in sig:
                ddw = plus(
                    mul(k, log["DDJ"], weight(k - 1, m)),
                    mul(m, log["DDG"], weight(k, m - 1)),
                    mul(k * (k - 1), log["DJ"], log["DJ"], weight(k - 2, m)),
                    mul(m * (m - 1), log["DG"], log["DG"], weight(k, m - 2)),
                    mul(2 * m * k, log["DJ"], log["DG"], weight(k - 1, m - 1)),
                )
                return plus(mul(wt, Pss), mul(2, dw, Ps), mul(ddw, P))
            return plus(mul(wt, Pv if path == "V" else Ps), mul(dw, P))
        return mul(wt, P)

    return row


def projections(d, s, cols, data):
    """Ordinary centered scalar matchings on all the selected rows."""
    H = 9 - s
    W = s
    assert s in (2, 4, 6)
    logs = logdata(data, 30 + d, H, W)
    row = derive(logs, H, W)

    def actual(j, sig):
        v = row(j, sig, 15 + d)
        y = Counter()
        for (cut, m), val in v.items():
            if cut == j - s and ax.weight(m) <= W:
                names, b = ax.project(s, m)
                for i, w in enumerate(b):
                    y[names, i] += w * val * (-2) ** cut
        return {k: v for k, v in y.items() if v}

    return [actual(*z) for z in cols]
