"""Two open legs on ECCAA. Compute and check a rational section and the next differential."""

from graded import *
from flint import nmod_mat, fmpz_mat
from math import lcm

t = ((5, 3, 3, 1, 1), 0)


def stamp(*a):
    print(
        *a,
        round(time.process_time(), 3),
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        flush=True,
    )


def frames(p):
    out = defaultdict(dict)

    def rec(w, r, l):
        if not w:
            if r == 0:
                yield l
            return
        i, g = w[0]
        for s, j in (
            [("L", 0)] if g == "L" else [("A", 0), ("B", 1), ("C", 2), ("D", 1)]
        ):
            if j > r or l and l[-1] > (i, s):
                continue
            yield from rec(w[1:], r - j, l + ((i, s),))

    for w in generators(13, 8 + p):
        group = tuple(i for i in w if i[0] != 1)
        for q in rec(w, p, ()):
            v = basis(q, t)[0]
            if v:
                out[group][q] = v
    return out


@cache
def embed(s, r, i, j, k):
    x = local.split(s[1], local.spin(i), local.spin(j), 0, local.spin(k)).get(r[1], 0)
    if not x:
        return Q(0)
    return rat(x) * sum(
        f for w, f in paths(s[0], t[0]).items() if middle(s[0], w[: i[0]]) == r[0]
    )


def odd(i):
    return i[1] in "BD"


def after(q, i):
    return sum(j > i and odd(j) for j in q)


@cache
def terms(i, op):
    return tuple(local.rules(i, op))


def step(w, op):
    for i in sorted(set(w)):
        q = remove(w, i)
        for u, h in terms(i, op):
            sign = sum(odd(j) for j in q)
            if odd(i):
                sign -= after(w, i)
            g = u[0]
            sign += odd(g) * after(q, g)
            k = add(q, g)
            if len(u) == 1:
                coef = rat(h) * w.count(i) * local.pm(sign)
                for a, (E, D) in pull(w, t, i).items():
                    if a in pull(k, t, g):
                        yield k, (pull(k, t, g)[a][1] * E) * coef
            else:
                j = u[1]
                coef = rat(h) * w.count(i) * local.pm(sign + odd(j) * after(k, j))
                if op == "O":
                    r = t[0], 1
                    for a, (E, D) in pull(w, t, i).items():
                        if a in pull(k, r, g):
                            f = coef * embed(a, r, g, j, i)
                            if f:
                                yield k, pull(k, r, g)[a][1] * E * f
                    continue
                v = add(k, j)
                for r, (_, N) in pull(v, t, j).items():
                    for a, (E, D) in pull(w, t, i).items():
                        if a in pull(k, r, g):
                            f = coef * embed(a, r, g, j, i)
                            if f:
                                yield v, N * pull(k, r, g)[a][1] * E * f


def assemble(src, ops):
    rows = {}
    for w, n in src.items():
        for op in ops:
            for k, A in step(w, op):
                key = (op, k)
                if key not in rows:
                    rows[key] = {}
                row = rows[key]
                assert A.ncols() == n
                row[w] = row[w] + A if w in row else A
    return rows


def flatten(rows, src):
    x, n = offset(src)
    y, m = offset({k: next(iter(l.values())).nrows() for k, l in rows.items()})
    A = M(m, n)
    for k, r in rows.items():
        for w, B in r.items():
            for i, a in enumerate(y[k]):
                for j, b in enumerate(x[w]):
                    A[a, b] = B[i, j]
    return A


def simple(A):
    Z = fmpz_mat(A.nrows(), A.ncols())
    for i in range(A.nrows()):
        h = lcm(*(int(A[i, j].denominator) for j in range(A.ncols())))
        for j in range(A.ncols()):
            Z[i, j] = int(A[i, j] * h)
    return Z


def basisframe(f):
    A = flatten(assemble(f, ["T", "O"]), f)
    m, n = A.nrows(), A.ncols()
    assert n == sum(f.values())
    if not m:
        return eye(n)
    Z = simple(A)
    q = nmod_mat(Z, 251)
    rows = pivot(q.transpose())
    cols = pivot(q)
    free = sorted(set(range(n)) - set(cols))
    assert len(rows) == len(cols)
    X = part(A, rows, cols).inv() * part(A, rows, free)
    B = M(n, len(free))
    for i, c in enumerate(cols):
        for j in range(len(free)):
            B[c, j] = -X[i, j]
    for j, c in enumerate(free):
        B[c, j] = 1
    assert A * B == M(m, len(free))
    return B


def out(d, op):
    y = {}
    for w in d:
        a = step(w, op)
        for k, V in a:
            r = y.setdefault(k, {})
            r[w] = r[w] + V if w in r else V
    return y


def mat(d, m, y):
    x, mx = offset(d)
    z, mz = offset(m)
    A = M(mz, mx)
    for k, r in y.items():
        for w, B in r.items():
            assert B.ncols() == len(x[w]) and B.nrows() == len(z[k])
            for i, a in enumerate(z[k]):
                for j, b in enumerate(x[w]):
                    A[a, b] = B[i, j]
    return A


def direct(p):
    f = frames(p)
    E = {}
    for k, v in f.items():
        E[k] = basisframe(v)
        stamp("section", p, k, E[k].nrows(), E[k].ncols())
    m = sum(v.ncols() for v in E.values())
    start = 0
    B = M(sum(sum(v.values()) for v in f.values()), m)
    s = 0
    for V in E.values():
        for i in range(V.nrows()):
            for j in range(V.ncols()):
                if V[i, j]:
                    B[start + i, s + j] = V[i, j]
        start += V.nrows()
        s += V.ncols()
    return {w: n for d in f.values() for w, n in d.items()}, B


def rank():
    f, B = direct(2)
    assert B.ncols() == 887
    m = {w: n for d in frames(3).values() for w, n in d.items()}
    d = out(f, "cut")
    D = mat(f, m, d)
    stamp("cut", D.nrows(), D.ncols())
    del d
    V = D * B
    del D
    stamp("projecting")
    # A scalar reverse shift followed by the scalar forward shift.
    r = out(m, "T")
    a = {k: next(iter(x.values())).nrows() for k, x in r.items()}
    alpha = mat(m, a, r)
    u = mat(a, m, out(a, "U"))
    V -= u * (alpha * V) / 22
    stamp("projected", u.nrows(), u.ncols(), V.ncols())
    assert alpha * V == M(alpha.nrows(), V.ncols())
    del alpha, u
    Z = simple(V)
    del V
    stamp(
        "rank", Z.nrows(), Z.ncols(), max(abs(int(a)).bit_length() for a in Z.entries())
    )
    P = nmod_mat(Z, 251)
    r = pivot(P)
    s = pivot(P.transpose())
    stamp("prime", len(r), len(s))
    assert len(r) == len(s) == 541
    # certify rational upper bound by a right nullspace
    C = sorted(set(range(887)) - set(r))

    def sub(X, I, J):
        return fmpz_mat(len(I), len(J), [X[i, j] for i in I for j in J])

    X = sub(Z, s, r)
    R = sub(Z, s, C)
    Q = X.solve(R)
    stamp("solved")
    assert sub(Z, range(Z.nrows()), r) * Q == M(sub(Z, range(Z.nrows()), C))
    stamp("ECCAA", 887, 345, 541, 887 - 345 - 541)


if __name__ == "__main__":
    rank()
