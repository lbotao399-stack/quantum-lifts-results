"""All lower primary types needed to multiply to level twelve, at every cubic."""

from collections import Counter
from functools import cache
from leigh import space, derivative
from pencil import split_at, diagonal, value
from couplings import add
from traces18 import reverse, rank, integral
from flint import fmpq_poly


def project(col, s):
    v = Counter()
    for k, x in col.items():
        r, b = reverse(k)
        if k > r:
            v[r] += s * b * x
        elif k != r or b == s:
            v[k] += x
    return {k: x for k, x in v.items() if x}


@cache
def magnetic(w, y, s):
    d, p, m = w
    if y < 2:
        return ()
    return tuple(
        k
        for i in range(3)
        for k in space((d, i, p, m), y)
        if project({k: 1}, s) == {k: 1}
    )


@cache
def ranks(w, y, s):
    matrix = []
    endpoint = []
    for k in magnetic(w, y, s):
        c = split_at(k, 0)
        matrix.append([project(c, s), project(add(split_at(k, 1), -1, c), s)])
        endpoint.append(integral(project(split_at(k, None), s)))
    diag = diagonal(matrix)
    factors = [f for f in diag if f.degree()]
    if factors:
        assert (w, y, s) == ((3, 0, 0), 2, 1)
        print("Level six current factors", list(map(str, factors)))
        prod = fmpq_poly([1])
        for f in factors:
            prod *= f
        h = fmpq_poly([0, 1])
        assert prod == h**2 * (h**3 + 8) ** 2
        assert sum(int(f % (h**3 + 8) == 0) for f in factors) == 2
    r = len(diag)
    assert rank(endpoint) == r
    nums = [rank([integral(value(v, t)) for v in matrix]) for t in (-2, 0, 1)]
    assert nums == [r - 2, r - 2, r] if factors else nums == [r, r, r]
    return r, nums[0]


def full():
    out = [Counter(), Counter()]
    for j in range(4, 9):
        for dots in range(j // 3 + 1):
            if (j - 3 * dots) % 2:
                continue
            d = (j - 3 * dots) // 2
            for m in range(dots // 2 + 1):
                p = dots - m
                w = d, p, m
                for s in (-1, 1):
                    for y in range(2, d + dots + 1):
                        n = len(magnetic(w, y, s))
                        for result, inc, outgoing in zip(
                            out, ranks(w, y - 1, s), ranks(w, y, s), strict=True
                        ):
                            size = n - inc - outgoing
                            assert size >= 0
                            for h, k in [(p - m, 1), (p - m - 2, -1)]:
                                if h >= 0:
                                    result[j, d + dots - y, h, s] += k * size
    return out


def run():
    expected = {
        (4, 0, 0, 1): 6,
        (5, 0, 1, -1): 3,
        (6, 0, 0, -1): 1,
        (6, 0, 0, 1): 2,
        (7, 0, 1, -1): 3,
        (8, 0, 0, 1): 30,
        (8, 1, 0, -1): 3,
    }
    for special, raw in enumerate(full()):
        prim = Counter()
        for key, n in raw.items():
            j, t, h, s = key
            z = (
                n
                - raw[j - 3, t - 1, h - 1, s]
                - raw[j - 3, t - 1, h + 1, s]
                + raw[j - 6, t - 2, h, s]
            )
            if z:
                prim[key] = z
        ans = expected.copy()
        if special:
            ans[6, 0, 0, 1] += 2
            ans[6, 1, 0, 1] = 2
        print(
            "Lower primaries", "enhanced" if special else "smooth", sorted(prim.items())
        )
        assert prim == ans
    # Explicit translation ranks for the only relevant subtractions.
    for w, y, s in [((2, 0, 0), 2, 1), ((1, 1, 0), 2, -1)]:
        derivs = [project(derivative({t: 1}, 2), s) for t in magnetic(w, y, s)]
        assert rank(derivs) == len(derivs)


if __name__ == "__main__":
    run()
