"""Reverse the two dotted species on diagonal symbols, keeping divided-jet multiplicities."""

from paths_local import FOUR
from cartan import Rows, sortpoly, cart, iproj, rows
from slots import O, sg, decode
from frame import expand, recipe
from collections import Counter
from functools import cache
import json


@cache
def turn(v, i, reverse):
    out = Counter()
    odd = 0
    for j, t in enumerate(v):
        for k, l in enumerate(t):
            a, b, s = decode(l)
            r = (a, b)[i]
            sign = sg(odd)
            odd += O[l]
            if reverse:
                if not (r and 2 not in s):
                    continue
                coef = 1
                x = l + 4 - (40, 8)[i]
            else:
                if 2 not in s:
                    continue
                coef = -(r + 1)
                x = l - 4 + (40, 8)[i]
            w = t[:k] + bytes([x]) + t[k + 1 :]
            n, z = sortpoly(v[:j] + (w,) + v[j + 1 :])
            if n:
                out[z] += n * sign * coef
    return tuple((w, n) for w, n in out.items() if n)


def shear(a, i, reverse=True):
    out = Counter()
    for v, n in a.items():
        for w, b in turn(v, i, reverse):
            out[w] += n * b
    return {w: n for w, n in out.items() if n}


def candidates(rank, w):
    if rank == 4:
        yield from json.loads((FOUR / "frame.json").read_text())["2"]
    else:
        for marked, plain, q in rows(w):
            if any(q.values()) and all(len(t) <= 2 * rank for v in q for t in v):
                yield recipe(marked, plain)


def check(rank, n):
    w = (2, 2, 2 * rank - 2, 1, 1)
    base = Rows()
    a = Rows()
    b = Rows()
    largest = 0
    for r in candidates(rank, w):
        x = cart(iproj(expand(r, w), w), rank)
        if not base.add(x):
            continue
        u = shear(x, 0)
        v = shear(x, 1)
        assert a.add(u) and b.add(v)
        # S f g R + 2 g S + 6 on the full singlet. No modular reduction here.
        y = Counter(shear(shear(shear(u, 1, False), 0, False), 1))
        for key, c in shear(v, 1, False).items():
            y[key] += 2 * c
        assert {v: c for v, c in y.items() if c} == {k: -6 * c for k, c in x.items()}
        largest = max(largest, len(x))
        if len(base.rows) == n:
            break
    assert len(base.rows) == len(a.rows) == len(b.rows) == n
    print(
        "planes",
        rank,
        "input",
        n,
        "plus",
        len(a.rows),
        "minus",
        len(b.rows),
        "largest support",
        largest,
        flush=True,
    )
    turn.cache_clear()
    sortpoly.cache_clear()


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    check(3, 129)
    check(4, 441)
