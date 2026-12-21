"""Read the independent bounds on the new columns before native expansion."""

from collections import Counter
from dimensions import code, read
from prepare import ROOT

DEGREE13 = set("GBBB EBBBB CBBBBB".split())
KERNEL12 = DEGREE13 | set(
    "HBBB GCBB GBBBA FBBBB ECBBB EBBBBA HCBB GCCB HBBBA GCBBA".split()
)
KERNEL14 = set("EDDB FEBB GDBB HCBB IBBB FDBBA EEBBA GCBBA HBBBA".split())
MULTIPLES = set("GDBB HCBB IBBB GCBBA HBBBA".split())


def kernel(s, y):
    return int(
        (y == 12 and s in KERNEL12)
        or (y == 14 and s in KERNEL14)
        or (y == 13 and s == "GCCAA")
    )


def seed(s, y):
    return int(
        (y == 11 and s in DEGREE13)
        or (y == 13 and s in KERNEL14 - MULTIPLES)
        or (y == 12 and s == "GCCAA")
    )


def bound(D, ideal):
    cart = Counter({((), 0): 1})
    for line in (ROOT / "data/cartan.txt").read_text().splitlines():
        s, y, h, n = line.split()
        k = read(s), int(y)
        assert k not in cart and int(h) >= int(n) >= 0
        cart[k] = int(n)
    assert len(cart) == 1878
    diff = {}
    for t, x in D.items():
        for y, h in enumerate(x["stable"]):
            s = code(t)
            e = kernel(s, y)
            z = h - ideal[t, y] + e - cart[t, y]
            assert z >= 0
            if z:
                diff[s, y] = z
            if e:
                assert z == 0
    assert diff == {("EEEA", 14): 1, ("FEE", 14): 1}
    assert all(t in D and 0 <= i <= sum(t) for t, i in cart)
    print("diagonal lower bounds", len(cart) - 1, "excess", sorted(diff.items()))


def transfer(p, a, b, checks, process):
    # Count the two given lowest shapes and all admitted vertical strips separately.
    shapes = sorted(code(t) for (t, k), n in b.items() if n and k == 0 and sum(t) == 16)
    assert len(shapes) == 17
    data = {}
    bounds = Counter()
    for line in process(["./select", *shapes]).splitlines():
        tag, s, *v = line.split()
        if tag == "op":
            i, h, r, _, c, n = map(int, v)
            assert checks[read(s)]["operation"][i] == [a[read(s), i], r, c, n]
            continue
        if tag == "circle":
            w, t, h = v
            r = read(t)
            assert int(h) == checks[r]["one"][1][2]
            assert sum(read(w)) - sum(r) in (1, 3)
            bounds[s] += a[r, 1]
            continue
        assert tag == "select" and s not in data
        n, m, r, h, k, c, preimage_rank = map(int, v)
        assert m >= r == bounds[s] and h >= k == a[read(s), 2] and n == r + k + c
        data[s] = [n, m, r, h, k, c, preimage_rank]
    assert sorted(data) == shapes
    missed = trials = 0
    for line in process(["./transfer", *shapes]).splitlines():
        tag, s, *v = line.split()
        assert tag == "transfer"
        c, r, h, control, m, n = map(int, v)
        z = data.pop(s)
        t = read(s)
        assert c == z[5] and h == b[t, 0]
        checks[t]["transfer"] = z + [r, h]
        missed += int(control > 0)
        trials += m + n
        print(p, "transfer", s, *z, r, h, "unpermuted failure", control, "tests", m, n)
    assert not data and missed and trials > 12000
    print("verified", p, "checks", trials, "wrong-order failures", missed)

    q = set()
    for line in process(["./quadratic", *sorted(MULTIPLES)]).splitlines():
        tag, s, *v = line.split()
        if tag == "op":
            continue
        assert tag == "quadratic"
        h, k, r, i = map(int, v)
        assert h >= k == a[read(s), 1] == r + 1 and i == 1
        q.add(s)
        print(p, line)
    assert q == MULTIPLES
