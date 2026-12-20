"""One complete Taylor window, in increasing slot degree."""

import gc
import hashlib
import json
import resource
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(1, str(HERE.parent / "g2_d2_20261219"))
from characters import LIMIT, cochains, diagrams, top
from colour import N
from chain import Bundle, compressed_left, direct, pairH, transpose
from field import con, dir1, rr, kernel, mul8, P
from products import applyH, clearcup, needs


def extra(N, t, y):
    """Deficits proved independently by the lowering and parity arguments."""
    if N == 4:
        return int(t == (4, 2, 2, 2, 2) and y == 9)
    if y == 10 and t == (7, 4, 4):
        return 1
    if y != 7 or len(t) < 5:
        return 0
    return int(all(a - (2 if j < 5 else 0) in (0, 1) for j, a in enumerate(t)))


def path(t, y):
    return dir1 / ("q" + "".join(chr(64 + x) for x in t) + "_" + str(y) + ".npz")


def save(t, y, Q):
    np.savez(
        path(t, y), **{"b" + "".join(chr(64 + x) for x in w): v for w, v in Q.items()}
    )


def load(t, y):
    with np.load(path(t, y)) as f:
        return {tuple(ord(c) - 64 for c in k[1:]): v for k, v in f.items()}


def augment(t, y, L, want):
    # Keep the first independent translated or multiplied columns against L.
    parent = sorted(needs(t, N), key=lambda row: (-sum(row[0]), row[0], row[2]))
    n = next(iter(L.values())).shape[1]
    B = np.zeros((n, 0), dtype="b")
    cols = {w: [] for w in L}
    route = []
    for s, op, k in parent:
        m = y - (sum(t) - sum(s)) * (op == "M")
        if not path(s, m).exists():
            continue
        A = applyH(s, t, m, load(s, m), op, k)
        M = pairH(L, A).astype("b")
        X = np.hstack((B, M))
        j = rr(con(X), all=False, free=True)[2]
        old = B.shape[1]
        assert np.array_equal(j[:old], np.arange(old))
        if len(j) == old:
            continue
        assert len(j) <= want, (N, t, y, len(j), want)
        chosen = j[old:] - old
        B = X[:, j]
        for w in L:
            cols[w].append(A[w][:, chosen])
        route.append([list(s), op, k, chosen.tolist()])
        if len(j) == want:
            break
    assert B.shape[1] == want, (N, t, y, B.shape[1], want)
    return {w: np.hstack(x) for w, x in cols.items()}, route


def zero(a):
    return all(not b.any() for b in a.values())


def checksum(d):
    h = hashlib.sha256()
    for w in sorted(d):
        h.update(bytes(w) + b"\0")
        h.update(d[w].tobytes())
    return h.hexdigest()


def coordinates(V):
    return [
        {"signature": list(w), "values": v[:, 0].tolist()} for w, v in sorted(V.items())
    ]


def outside(t, y, R, L, Q):
    h = next(iter(R.values())).shape[1]
    assert np.array_equal(pairH(L, R), np.eye(h, dtype="b"))
    if Q is None:
        assert h == 1
        v = np.ones((1, 1), dtype="b")
    else:
        v = kernel(con(pairH(L, Q).T)).astype("b")
        assert v.shape == (h, 1)
    j = int(np.flatnonzero(v)[0])
    v = (((v.astype("i") * pow(int(v[j, 0]), -1, P) + P // 2) % P) - P // 2).astype("b")
    a = {w: M[:, j : j + 1] for w, M in R.items()}
    b = {w: mul8(M, v) for w, M in L.items()}
    assert zero(direct(t, y, a)) and zero(transpose(t, y - 1, b))
    assert pairH(b, a).tolist() == [[1]]
    if Q is not None:
        assert not pairH(b, Q).any()
    return dict(
        index=j,
        dual=v[:, 0].tolist(),
        representative=coordinates(a),
        functional=coordinates(b),
    )


def diagram(t, review):
    d = sum(t)
    c = cochains(N, t)
    raw = [x + y for x, y in c]
    if not t:
        return dict(t=[], C=c, ranks=[0], H=[1], products=[0], stable=[1], routes={})
    terminal = top(N, t)
    short = d > 2 and (not terminal or d == LIMIT[N] // 2)
    ranks = [0]
    h = [0]
    routes = {}
    old = None
    for y in range(1, d + 1):
        new = None
        if short and y == d:
            r, u = 0, terminal
        elif short and y == d - 1:
            assert sum(old.image.values()) == raw[y]
            r = raw[d] - terminal
            u = raw[y] - old.rk - r
        else:
            new = Bundle(t, y, old.piv if old else {})
            assert sum(new.domain.values()) == raw[y]
            r, u = new.rk, new.h
        assert u >= 0 and r >= 0 and raw[y] == u + r + ranks[-1]
        ranks.append(r)
        h.append(u)
        if u and y == d:
            assert u == terminal
            # The top representatives can only be needed below maximum degree.
            if not short:
                R = new.right()
                save(t, y, R)
                routes[y] = dict(top=u, digest=checksum(R))
        elif u:
            if new is None:
                L = compressed_left(old, u, 997 * raw[y] + d)
            else:
                L = old.left(new.lc)
                if review:
                    R = new.right()
                    assert np.array_equal(pairH(L, R), np.eye(u, dtype="b"))
                    assert zero(direct(t, y, R))
            if review:
                assert zero(transpose(t, y - 1, L))
            want = u - extra(N, t, y)
            if want:
                Q, history = augment(t, y, L, want)
                if review and new is not None:
                    assert zero(direct(t, y, Q))
                save(t, y, Q)
                routes[y] = dict(rank=want, parents=history, digest=checksum(Q))
            if want < u:
                assert want + 1 == u and new is not None
                routes.setdefault(y, dict(rank=0, parents=[]))["complement"] = outside(
                    t, y, new.right(), L, Q if want else None
                )
        if new is not None:
            new.thin()
        old = new
    dec = sum((-1) ** i * k[0] for i, k in enumerate(c))
    inc = sum((-1) ** i * k[1] for i, k in enumerate(c))
    delta = int(N == 3 and t == (7, 4, 4))
    assert dec == sum(h[::2]) - delta and inc == -sum(h[1::2]) + delta, (N, t, h, c)
    stable = [z - extra(N, t, i) for i, z in enumerate(h)]
    pr = [
        z - int(2 <= i <= N and t == (i,) + (1,) * (d - i))
        for i, z in enumerate(stable)
    ]
    assert min(pr) >= 0
    clearcup()
    return dict(
        t=list(t), C=c, ranks=ranks, H=h, products=pr, stable=stable, routes=routes
    )


def run(cap, review):
    results = []
    for t in diagrams(N):
        if sum(t) > cap:
            break
        start = time.monotonic()
        row = diagram(t, review)
        results.append(row)
        if len(results) % 15 == 0:
            gc.collect()
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        print(
            N,
            len(results),
            t,
            row["H"],
            round(time.monotonic() - start, 2),
            peak,
            flush=True,
        )
    return results


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    result = run(int(sys.argv[1]), bool(int(sys.argv[2])))
    Path(sys.argv[3]).write_text(
        json.dumps(result, separators=(",", ":"), sort_keys=True) + "\n"
    )
