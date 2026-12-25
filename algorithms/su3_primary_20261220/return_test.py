"""Check every ordering of the four odd replacements on the length-seven parent."""

from collections import Counter
from itertools import permutations, product


def remove(i, alpha, w):
    # A lowering through an ordered word of raisings on the compact singlet.
    out = Counter()
    for p, (j, beta) in enumerate(w):
        f = (-1) ** p
        head = w[:p]
        tail = w[p + 1 :]
        if i == j and alpha == beta:
            out[head + tail] += 4 * f
        for r, (k, gamma) in enumerate(tail):
            a = head + tail[:r]
            b = tail[r + 1 :]
            if alpha == beta and k == i:
                out[a + ((j, gamma),) + b] -= f
            if i == j and alpha == gamma:
                out[a + ((k, beta),) + b] += f
    return {u: n for u, n in out.items() if n}


def lower(v, z):
    r = Counter()
    for w, c in v.items():
        for h, f in remove(*z, w).items():
            r[h] += c * f
    return {u: n for u, n in r.items() if n}


def check():
    original = tuple(product((2, 3), ("+", "-")))
    for order in permutations(original):
        v = {order: 1}
        for z in original:
            v = lower(v, z)
        parity = sum(a > b for j, a in enumerate(order) for b in order[j + 1 :])
        assert v == {(): 240 * (-1) ** parity}
    v = {original: 1}
    for z in original:
        v = lower(v, z)
        print(z, v)
    print("24 orders, full return", (10 - 2) * v[()])
    assert (10 - 2) * v[()] == 1920


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check()
