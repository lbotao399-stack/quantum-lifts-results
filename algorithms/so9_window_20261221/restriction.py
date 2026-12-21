"""Rational rank on the one-pair part of the stable restriction."""

from endone import *


def sources(v):
    for s, i, j in vertical(v):
        for k in range(len(s) + 1):
            if k and s[k - 1] <= (s[k] if k < len(s) else 0):
                continue
            t = middle(s, (k,))
            yield s, i, j, t


@cache
def branch(a, s, t):
    return sum(f for w, f in paths(a, t).items() if middle(a, w[:-1]) == s)


@cache
def op(r, s, u, i, j, a):
    ans = defaultdict(Q)
    v, spin = r
    for (x, y), f in local.rules(a, "ins"):
        n = -x[0] * y[0] * rat(f)
        if x[1] != "A":
            x, y = y, x
            n *= -local.pm(local.spin(x) + local.spin(y) - local.spin(a))
        assert x[1] == "A" and y[1] in "BD"
        n *= rat(
            local.split(spin, local.spin(x), local.spin(y), 0, spin).get(
                local.spin(y), 0
            )
        )
        if not n:
            continue
        for v1, z in mark(v, s, i, j, y[0]).items():
            if z:
                ans[x, y, (v1, local.spin(y))] += n * z
    return tuple((k, z) for k, z in ans.items() if z)


def closed_check(A, columns, m, rows):
    # Substitute directly in all traceless rows and in the differential,
    # retaining every possible U coefficient. Marked hooks are inserted
    # in unprojected exterior-pair coordinates by Full.pair.
    end = A.n
    uvars = []
    witness = defaultdict(dict)
    cut = set()
    for (op, w, s, i), idx in A.inputs.items():
        if op == "cut":
            cut.add((w, s, i))
            for j, entry in zip(
                idx, rows.get((w, s, i), [{} for _ in idx]), strict=True
            ):
                witness[j] = {k + end - m: f for k, f in entry.items() if k >= m}
        else:
            uvars.extend(idx)
        A.odd(w, s, i, idx, op)
    assert all(
        w[0] == "closed" or w in cut or not any(j >= m for d in X for j in d)
        for w, X in rows.items()
    )
    remap = {j: k for k, j in enumerate(uvars)}
    U = len(remap)
    system = []
    for block in A.rows.values():
        for row in block:
            z = defaultdict(Q)
            for j, a in row.items():
                if j in remap:
                    z[remap[j]] += a
                elif j >= end:
                    z[j - end + U] += a
                else:
                    for k, b in witness[j].items():
                        z[k - end + U] += a * b
            system.append({j: a for j, a in z.items() if a})
    h = solve([{k: v for k, v in x.items() if k < U} for x in system], U)
    r = solve(system, U + columns)
    print("unprojected", len(system), U, U - h, "closed columns", r - h)
    assert r - h == columns


def exact(v):
    t = (v, 0)
    F = Full(t, 10)
    rows, m, _ = equations(t, 10, "blocks")
    null = solve(
        [{k: f for k, f in x.items() if f} for g in rows.values() for x in g], m
    )
    print("degree-zero domain", m, "kernel", null, flush=True)

    def put(w, A, h):
        if not h:
            return
        if w not in rows:
            rows[w] = [{} for _ in range(A.nrows())]
        assert A.nrows() == len(rows[w]) and A.ncols() == 1
        for a, d in enumerate(rows[w]):
            if A[a, 0]:
                d[col] = d.get(col, Q(0)) + A[a, 0] * h
                if not d[col]:
                    del d[col]

    col = m
    for s, i, j, u in sources(v):
        for X in scalar((u, 0)):
            for w, A in X.items():
                for a in set(w):
                    q = remove(w, a)
                    for r, (E, _) in pull(w, (u, 0), a).items():
                        c = branch(r[0], s, u) * w.count(a)
                        if not c:
                            continue
                        B = E * A
                        if not any(B.entries()):
                            continue
                        if a[1] == "L":
                            for (x, y), h in looprules(a[0]).items():
                                for b, z in mark(r[0], s, i, j, y[0]).items():
                                    F.pair(
                                        q,
                                        r,
                                        (b, local.spin(y)),
                                        x,
                                        y,
                                        range(F.n + col - m, F.n + col - m + 1),
                                        B,
                                        a[0] * c * h * z,
                                    )
                            for l, f in mark(r[0], s, i, j, 1).items():
                                put(("closed", q, r, l), B, a[0] * f * c)
                        else:
                            for (x, y, middle1), f in op(r, s, v, i, j, a):
                                b = add(q, x)
                                if not basis(b, middle1)[0]:
                                    continue
                                e = pull(b, middle1, x)
                                if r not in e:
                                    continue
                                put((b, middle1, y), e[r][1] * B, c * f)
            col += 1
    closed_check(F, col - m, m, rows)
    ls = [{k: f for k, f in x.items() if f} for g in rows.values() for x in g]
    k = solve(ls, col)
    cc = solve(
        [
            {k: f for k, f in x.items() if f}
            for w, g in rows.items()
            if w[0] == "closed"
            for x in g
        ],
        col,
    )
    assert (v, m, null, col - m, col - m - k + null, col - cc, cc - m - k + null) == (
        (5, 4, 2, 2, 2),
        82,
        0,
        17,
        13,
        5,
        8,
    )
    print(
        "rho",
        v,
        "new",
        col - m,
        "joint",
        col - m - k + null,
        "closed",
        col - cc,
        "open",
        cc - m - k + null,
        "time",
        time.process_time(),
    )


if __name__ == "__main__":
    for s in sys.argv[1:]:
        exact(tuple(ord(c) - 64 for c in s))
