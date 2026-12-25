"""Trace complexes, including every Taylor jet at the Leigh-Strassler weight."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations
from math import lcm
import gzip
import json
from pathlib import Path
import subprocess
from flint import fmpz_mat

rho = Fraction(12345, 678)
he = Fraction(4321, 97)
q = (1 - rho) / (1 + rho)
h = he / (1 + rho)
# Three scalars, their three complementary fermions, b, and the ghost.
deg = (1, 1, 1, 2, 2, 2, 3, 0)
charge = (0, 1, 2, 0, -1, -2, 0, 0)
ferm = (0, 0, 0, 1, 1, 1, 0, 1)


@cache
def odd(w):
    return sum(ferm[i] for i, _, _ in w) % 2


@cache
def cyclic(u):
    if len(u) < 2:
        return (), 0
    hits = [(u[i:] + u[:i], (-1) ** (odd(u[:i]) * odd(u[i:]))) for i in range(len(u))]
    v, e = min(hits)
    return (v, 0) if (v, -e) in hits else (v, e)


def normal(ts):
    v = []
    s = 1
    for t in ts:
        a, w = cyclic(t)
        s *= w
        if not s:
            return (), 0
        if odd(a):
            if a in v:
                return (), 0
            s *= (-1) ** sum(odd(z) for z in v if z > a)
        v.append(a)
    return tuple(sorted(v)), s


def pieces(y, bound):
    if not y:
        yield ()
        return
    for i in range(2, min(bound, y) + 1):
        for u in pieces(y - i, i):
            yield (i,) + u


@cache
def words(d, c, p, m, y):
    if not y:
        return ((),) if (d, c, p, m) == (0, 0, 0, 0) else ()
    if d + p + m < y or d > 3 * y:
        return ()
    out = []
    for k in range(8):
        if deg[k] > d:
            continue
        for i in range(p + 1):
            for j in range(m + 1):
                if k == 7 and not i + j:
                    continue
                for w in words(d - deg[k], (c - charge[k]) % 3, p - i, m - j, y - 1):
                    out.append(((k, i, j),) + w)
    return tuple(out)


@cache
def space(w, y):
    ans = set()
    parts = list(pieces(y, y))
    for u in words(*w, y):
        for sizes in parts:
            ts = []
            i = 0
            for j in sizes:
                ts.append(u[i : i + j])
                i += j
            k, s = normal(ts)
            if s:
                ans.add(k)
    return tuple(sorted(ans))


def terms(k, p, m, q, h):
    for i in range(p + 1):
        for j in range(m + 1):
            if i + j and (k != 7 or i + j < p + m):
                yield (7, i, j), (k, p - i, m - j), 1, False
                if k != 7:
                    yield (k, p - i, m - j), (7, i, j), 2 * ferm[k] - 1, False
            if k == 6:
                for a in range(3):
                    yield (a, i, j), (a + 3, p - i, m - j), 1, False
                    yield (a + 3, p - i, m - j), (a, i, j), -1, False
            if 3 <= k < 6:
                a, b, c = (k - 2) % 3, (k - 1) % 3, k - 3
                # q=None selects the separate Fermat potential with only cubes.
                potential = (
                    [(c, c, h)] if q is None else [(a, b, 1), (b, a, -q), (c, c, h)]
                )
                for x, y, z in potential:
                    yield (x, i, j), (y, p - i, m - j), z, True


def split(v, n, q=q, h=h):
    z = Counter()
    e = 1
    for j, t in enumerate(v):
        for i, (k, p, m) in enumerate(t):
            for a, b, x, project in terms(k, p, m, q, h):
                u = t[:i] + (a, b) + t[i + 1 :]
                w, f = normal(v[:j] + (u,) + v[j + 1 :])
                if f:
                    z[w] += e * f * x
                if project:
                    u = t[:i] + t[i + 1 :]
                    w, f = normal(v[:j] + (u, (a, b)) + v[j + 1 :])
                    if f:
                        z[w] -= e * f * Fraction(x, n)
            if ferm[k]:
                e = -e
    return {u: x for u, x in z.items() if x}


def matrix(rows, cols):
    r = {x: i for i, x in enumerate(rows)}
    a = fmpz_mat(len(rows), len(cols))
    for j, v in enumerate(cols):
        scale = lcm(*(Fraction(x).denominator for x in v.values()))
        for k, x in v.items():
            a[r[k], j] = int(scale * x)
    return a


@cache
def pattern(k):
    # Permutations without singleton traces, with their cycles.
    a = tuple(range(k))
    b = []
    for u in permutations(a):
        used = set()
        cycles = []
        for i in a:
            if i in used:
                continue
            t = []
            while i not in used:
                used.add(i)
                t.append(i)
                i = u[i]
            cycles.append(tuple(t))
        if min(map(len, cycles)) > 1:
            b.append((u, tuple(cycles)))
    return b


def fold(t, u):
    z, s = normal(tuple(tuple(u[i] for i in c) for c in t))
    oddp = [i for c in t for i in c if ferm[u[i][0]]]
    return z, s * (-1) ** (
        len(t) + sum(i > j for k, i in enumerate(oddp) for j in oddp[k + 1 :])
    )


@cache
def trace_relations(wt, y, n):
    # Group permutations agreeing outside n+1 positions. Take the signed sum.
    if y <= n:
        return []
    wts = {tuple(sorted(i for t in w for i in t)) for w in space(wt, y)}
    pats = pattern(y)
    S = set()
    for u in sorted(wts):
        z = {}
        for p, t in pats:
            w, r = fold(t, u)
            if r:
                z[p] = w, r
        for remaining in combinations(range(y), y - n - 1):
            src = {}
            for p, (w, r) in z.items():
                idx = tuple(p[i] for i in remaining)
                src.setdefault(idx, Counter())[w] += r
            for row in src.values():
                a = tuple(sorted((w, r) for w, r in row.items() if r))
                if a:
                    S.add(a if a[0][1] > 0 else tuple((w, -r) for w, r in a))
    return [dict(i) for i in sorted(S)]


def cycle(a, n):
    z = Counter()
    for v, i in a.items():
        for w, j in split(v, n).items():
            z[w] += i * j
    assert not any(z.values())


@cache
def livetwo(w):
    b = space(w, 2)
    out = [split(v, 3) for v in b]
    t = space(w, 3)
    if not b:
        return []
    a = matrix(b, [{v: z[u] for v, z in zip(b, out) if u in z} for u in t])
    B, r = a.transpose().nullspace()
    assert r == len(b) - a.rank()
    return [{v: int(B[i, j]) for i, v in enumerate(b) if B[i, j]} for j in range(r)]


def multiply(f, g):
    z = Counter()
    for x, i in f.items():
        for y, j in g.items():
            v, e = normal(x + y)
            if e:
                z[v] += e * i * j
    return {w: r for w, r in z.items() if r}


def ops(w):
    d, c, p, m = w
    for f in range(d + 1):
        for a in range(3):
            for b in range(p + 1):
                for g in range(m + 1):
                    u = (f, a, b, g)
                    v = (d - f, (c - a) % 3, p - b, m - g)
                    if u > v:
                        continue
                    for x in livetwo(u):
                        for y in livetwo(v):
                            z = multiply(x, y)
                            if z:
                                yield u, v, z


def derivative(v, dot):
    # The Taylor coordinates contain the inverse factorials.
    ans = Counter()
    for w, c in v.items():
        for i, t in enumerate(w):
            for j, letter in enumerate(t):
                a = list(letter)
                a[dot] += 1
                b = t[:j] + (tuple(a),) + t[j + 1 :]
                key, s = normal(w[:i] + (b,) + w[i + 1 :])
                if s:
                    ans[key] += s * a[dot] * c
    return {k: x for k, x in ans.items() if x}


@cache
def borders(w, y, n):
    return [split(v, n) for v in space(w, y - 1)] + trace_relations(w, y, n)


@cache
def counts(w, y, n):
    b = space(w, y)
    t = space(w, y + 1)
    s = trace_relations(w, y, n)
    relations = matrix(b, s).rank()
    i = matrix(b, borders(w, y, n)).rank() - relations
    for a in space(w, y - 1):
        cycle(split(a, n), n)
    j = (
        matrix(t, borders(w, y + 1, n)).rank()
        - matrix(t, trace_relations(w, y + 1, n)).rank()
    )
    assert len(b) - relations >= i + j
    return len(b) - relations, i, j, len(b) - relations - i - j


def additional(w, n, cols):
    rows = space(w, 4)
    b = borders(w, 4, n)
    return matrix(rows, b + list(cols)).rank() - matrix(rows, b).rank()


def products(w, n):
    cols = list(ops(w))
    for _, _, z in cols:
        cycle(z, n)
    return additional(w, n, [z for _, _, z in cols])


def singlets(n):
    ans = []
    for w in [(4, 0, 1, 1), (4, 0, 2, 0)]:
        cols = list(ops(w))
        both = [z for u, v, z in cols if u[2] + u[3] == v[2] + v[3] == 1]
        scalar = [
            z
            for u, v, z in cols
            if u[2] + u[3] == v[2] + v[3] == 1 and u[0] == v[0] == 2
        ]
        ans.append(tuple(additional(w, n, s) for s in [scalar, both]))
    return tuple(x - y for x, y in zip(*ans))


def reference():
    root = Path(__file__).resolve().parents[2]

    def read(path):
        if (root / path).exists():
            return (root / path).read_bytes()
        return subprocess.check_output(["git", "show", "HEAD:" + path], cwd=root)

    name = "certificates/"
    obj = json.loads(gzip.decompress(read(name + "ls_su3_P14_d2_cert.json.gz")))
    log = read(name + "exact_runs_2026-11-12/LS_P14_exact.log").decode()
    other = json.loads(log[log.index('{\n "hit"') :])
    for k in (
        "sectors",
        "rho",
        "h_e",
        "E1_src",
        "rank_d1_out",
        "rank_d2",
        "dim_V",
        "dim_im_Q0_tgt",
        "checks",
        "all_passed",
    ):
        assert obj[k] == other[k], k
    assert obj["all_passed"] and obj["field"] == "Q" and obj["hit"] == "j14"
    assert Fraction(obj["rho"]) == rho and Fraction(obj["h_e"]) == he
    assert (obj["E1_src"], obj["rank_d1_out"], obj["E2_src"], obj["rank_d2"]) == (
        5,
        3,
        2,
        1,
    )
    assert obj["dim_im_Q0_tgt"] == obj["dim_V"] == 12
    test = obj["checks"]
    assert Fraction(test["lam_R"]) == Fraction(test["minus_mu_Q1_O0"]) != 0
    assert (
        test["Q2_O0_zero_by_degree"]
        and test["R_not_in_V"]
        and test["lam_Q1_eq_mu_Q0_on_all_words"]
    )
    print("P14 input, recorded pairing", test["lam_R"])


def main():
    reference()
    for n in range(3, 7):

        def h0(d, p, m, y, c=0):
            return counts((d, c, p, m), y, n)[-1]

        ij = n - 3
        src = counts((7, 0, 0, 0), 5, n)
        assert (
            src
            == [
                (257, 67, 185, 5),
                (349, 74, 275, 0),
                (364, 74, 290, 0),
                (364, 74, 290, 0),
            ][ij]
        )
        assert h0(7, 0, 0, 4) == h0(4, 1, 1, 3) == 0
        for c in range(3):
            for d, y in [(3, 2), (4, 2), (5, 3), (5, 2)]:
                assert h0(d, 0, 0, y, c) == 0
        sig = h0(4, 1, 1, 4), h0(4, 2, 0, 4)
        assert sig == [(22, 16), (29, 22), (27, 21), (27, 21)][ij]
        ps = tuple(products((4, 0, p, m), n) for p, m in [(1, 1), (2, 0)])
        assert ps == ((22, 16) if n == 3 else (26, 20))
        assert singlets(n) == (5, 6)
        assert h0(1, 2, 2, 3) == h0(1, 3, 1, 3) == 1
        for p, m, rank in [(2, 2, 4), (3, 1, 2)]:
            assert h0(1, p, m, 4) == products((1, 0, p, m), n) == rank
        w = (4, 0, 1, 0)
        dy = [derivative({v: 1}, 1) for v in space((4, 0, 0, 0), 4)]
        row = (
            h0(4, 1, 0, 4),
            products(w, n),
            additional(w, n, [z for _, _, z in ops(w)] + dy),
        )
        print("N", n, "P14", src, "middle", sig, "products", ps, "j11", row)
        assert row == [(8, 8, 8), (14, 12, 13), (13, 12, 13), (13, 12, 13)][ij]
        assert (
            len(livetwo((3, 0, 1, 0)))
            == len(livetwo((0, 0, 2, 1)))
            == len(livetwo((1, 0, 0, 1)))
            == 1
        )
        assert h0(0, 2, 1, 2) == 1 and h0(3, 1, 0, 2) == 1
    # Restricting a single trace literally would not preserve the incoming image.
    w = (4, 0, 0, 0)
    x, y, z = ((i, 0, 0) for i in range(3))
    scalar = {((x, x), (y, z)): 1 - q, ((x, x), (x, x)): h}
    assert counts(w, 4, 3)[-1] == 3 and additional(w, 3, [scalar]) == 1
    print("Classical product ranks, singlets, trace restriction defect passed")


if __name__ == "__main__":
    main()
