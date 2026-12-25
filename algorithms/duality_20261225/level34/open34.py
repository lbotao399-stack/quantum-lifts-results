"""Three-row calculation in Taylor degree 17. Uses the standard library."""

from collections import Counter
from functools import cache
from itertools import product
from data34 import B, C, HERE, OPEN, diagram, name, horizontal


@cache
def add(t, k):
    """Pieri rule on at most three ordinary rows."""
    x, y, z = t + (0,) * (3 - len(t))
    out = []
    for j, l in product(range(min(k, x - y) + 1), range(min(k, y - z) + 1)):
        if j + l <= k:
            w = tuple(i for i in (x + k - j - l, y + j, z + l) if i)
            assert horizontal(t, w)
            out.append(w)
    return tuple(out)


def det(t, i=1):
    return tuple(a + i for a in t + (0,) * (3 - len(t)))


def first_hook(t, k):
    # (k,1) = h_k h_1 - h_{k+1}
    a = Counter(u for s in add(t, k) for u in add(s, 1))
    a.subtract(add(t, k + 1))
    assert min(a.values()) >= 0
    return +a


def second_hook(t, k):
    # (k,1,1) = det h_{k-1}
    return Counter(det(u) for u in add(t, k - 1))


def exterior(t):
    # Wedge square of (2,1) in three variables.
    a = second_hook(t, 4)
    for u, v in first_hook(t, 2).items():
        a[det(u)] += v
    # (3,3) = det^3 h_3(V^*)
    for u in OPEN:
        if horizontal(u, det(t, 3)):
            a[u] += 1
    return a


def factors(t):
    d = 17 - sum(t)
    if d in (3, 5, 7):
        yield 1, first_hook(t, d - 1)
    if d in (4, 6):
        yield 2, second_hook(t, d - 2)
    if d == 6:
        yield 2, exterior(t)
    if d == 7:
        for u, v in first_hook(t, 2).items():
            yield 3, Counter({s: v * w for s, w in second_hook(u, 2).items()})


def tensor():
    a = {t: Counter() for t in OPEN}
    bases = Counter()
    mids = set()
    for t, v in B.items():
        if len(t) > 3 or not 10 <= sum(t) <= 14:
            continue
        z = v["checks"].get("open", [])
        for q, S in factors(t):
            for u, h in S.items():
                assert u in a
                for p, (_, _, r) in enumerate(z):
                    if not r:
                        continue
                    a[u][p, q] += h * r
                    if p + q == 5:
                        assert (p, q, h * r) == (3, 2, 1) and sum(t) == 13
                        bases[name(t), name(u)] += 1
                        mids.update(first_hook(t, 2))
    assert len(bases) == 10 and set(bases.values()) == {1}
    assert all(B[u]["checks"]["open"][5][2] == 0 for u in mids)
    return a, bases, mids


def fields(path=HERE / "matrices34.txt"):
    out = {}
    for line in path.read_text().splitlines():
        z = line.split()
        if not z:
            continue
        if z[0] == "prime":
            p = int(z[1])
            assert p not in out
            out[p] = []
        else:
            out[p].append(z)
    assert list(out) == [251, 239]
    return out


def determinant(z, n):
    """Bareiss algorithm on the listed integer representatives."""
    assert len(z) == n * n and n > 0
    a = [z[i : i + n] for i in range(0, n * n, n)]
    old = sgn = 1
    for i in range(n - 1):
        j = next(j for j in range(i, n) if a[j][i])
        if i != j:
            a[i], a[j] = a[j], a[i]
            sgn = -sgn
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                v = a[i][i] * a[j][k] - a[i][k] * a[j][i]
                assert v % old == 0
                a[j][k] = v // old
        old = a[i][i]
    return sgn * a[-1][-1]


def verify(p, lines):
    a, base, mids = tensor()
    tags = set()
    used = set()
    drops = Counter()
    br = Counter()
    higher = []
    spectator = set()
    short = set()
    n = 0
    for r in lines:
        if r[0] == "e2":
            t = diagram(r[1])
            assert t in a and t not in tags
            tags.add(t)
            z = list(map(int, r[2:]))
            assert len(z) == 24
            prev = 0
            for i, (d, v, h) in enumerate(zip(z[::3], z[1::3], z[2::3])):
                assert d == prev + v + h and min(v, h) >= 0
                a[t][i, 0] = h
                n += d
                prev = v
            assert prev == 0
        if r[0] == "op":
            t = diagram(r[1])
            i, x, m, y, l, c, b = map(int, r[2:])
            assert i in (1, 3, 5) and t in tags and (t, i) not in used
            used.add((t, i))
            assert (
                x == m
                and x + b == a[t][i, 0]
                and y == l == a[t][i - 1, 1]
                and c >= x + y
            )
            assert 0 <= b <= a[t][i - 2, 1]
            br[t, i] = b
            drops[t, 17 - i] += b
        if r[0] == "higher":
            assert r[:5] == ["higher", "HED", "5", "6", "rows"]
            assert list(map(int, r[5:11])) == list(range(6))
            assert r[11] == "columns" and list(map(int, r[12:18])) == [0, 1, 2, 3, 4, 6]
            assert r[18] == "values"
            v = determinant(list(map(int, r[19:])), 6)
            assert v % p
            higher.append((v, v % p))
            drops[diagram("HED"), 14] += 1
        if r[0] == "pivot":
            assert int(r[1]) == p and int(r[2]) % p
        if r[0] == "spectator":
            t = diagram(r[1])
            assert t not in spectator
            spectator.add(t)
            d, b, m, h = map(int, r[2:6])
            assert b == exterior(diagram("ECC"))[t]
            assert r[6] == "rows" and len(r[7:]) == m * d
            assert h == m == int(any(int(v) % p for v in r[7:]))
            drops[t, 14] += h
        if r[0] == "nonquadratic":
            assert r[2] == "4" and r[4] == "1"
            short.add(diagram(r[1]))
    assert tags == set(OPEN)
    assert len(higher) == sum(r[0] == "pivot" for r in lines) == 1
    assert (
        short
        == {
            t
            for t, v in B.items()
            if len(t) <= 3
            and sum(t) == 11
            and v["checks"].get("open")
            and v["checks"]["open"][1][2]
        }
        and len(short) == 11
    )
    assert spectator == set(exterior(diagram("ECC")))
    want = {(t, i) for t in OPEN for i in (1, 3, 5) if a[t][i, 0] + a[t][i - 1, 1]}
    assert want == used, (want - used, used - want)
    assert br[diagram("HED"), 3] == 5
    assert {(name(t), i): b for (t, i), b in br.items() if i != 3 and b} == {
        ("FFE", 5): 1
    }
    assert {(name(t), y): v for (t, y), v in drops.items() if v} == {
        ("GGC", 14): 1,
        ("GFD", 14): 4,
        ("GEE", 14): 3,
        ("HED", 14): 6,
        ("HFC", 14): 3,
        ("IDD", 14): 2,
        ("JDC", 14): 1,
        ("IEC", 14): 3,
        ("FFE", 14): 1,
        ("FFE", 12): 1,
    }
    H = {}
    for t in OPEN:
        z = Counter()
        for (i, q), v in a[t].items():
            if v:
                assert i + q <= 5
                z[17 - i - q] += v
        for y in (12, 14):
            z[y] -= drops[t, y]
            z[y + 1] -= drops[t, y]
        assert min(z.values()) >= 0
        H[t] = [z[y] for y in range(18)]
    return a, H, n, br, drops, higher[0]


def finite(path=HERE / "matrices34.txt", show=False):
    checks = [verify(p, z) for p, z in fields(path).items()]
    assert checks[0][:-1] == checks[1][:-1]
    a, H, n, br, drops, _ = checks[0]
    out = {}
    for t in OPEN:
        stable = C[t]["stable"]
        image = [d - (H[t][y] if y % 2 == 0 else 0) for y, d in enumerate(stable)]
        assert min(image) >= 0
        finite = [d + (H[t][y + 1] if y % 2 == 0 else 0) for y, d in enumerate(image)]
        out[t] = dict(stable=stable, stable_image=image, H=finite, ideal_H=H[t])
    if show:
        _, base, mids = tensor()
        print("degree 17 preserving coordinates", n)
        print("total before drops", sum(sum(v.values()) for v in a.values()))
        print("length 12 bases", *sorted(base))
        print("intermediate shapes", " ".join(sorted(map(name, mids))))
        print("higher determinants", checks[0][-1], checks[1][-1])
        print(
            "shape  open p=0..7 | (1,1) (0,2) (2,1) (1,2) (0,3) | open, total pairs to 14 | ideal 12..17"
        )
        for t in OPEN:
            print(
                name(t),
                *(a[t][i, 0] for i in range(8)),
                "|",
                *(a[t][i, q] for i, q in [(1, 1), (0, 2), (2, 1), (1, 2), (0, 3)]),
                "|",
                br[t, 3],
                drops[t, 14],
                "|",
                *H[t][12:],
            )
        print("total by length", *map(sum, list(zip(*H.values()))[12:]))
    return out


if __name__ == "__main__":
    finite(show=True)
