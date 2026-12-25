"""One xi leg. Exact equations without projecting either endpoint kernel."""

from rational import *
import loop
import os
from math import lcm, gcd


def stamp(*a):
    print(
        *a,
        round(time.process_time(), 3),
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        flush=True,
    )


@cache
def embed(s, r, t, i, j, k):
    p = local.split(s[1], local.spin(i), local.spin(j), t[1], local.spin(k)).get(
        r[1], 0
    )
    if not p:
        return Q(0)
    return rat(p) * sum(
        f for w, f in paths(s[0], t[0]).items() if middle(s[0], w[: i[0]]) == r[0]
    )


@cache
def action(i, op):
    return tuple(local.rules(i, op))


def oddinputs(t, n):
    for op, N in [("cut", n), ("U", n + 1)]:
        for k in range(1, sum(t[0]) - N + 1):
            for name in "DB":
                i = (k, name)
                for u in parents(t, i):
                    for w in generators(sum(u[0]), N):
                        yield op, w, u, i


@cache
def scalar(t):
    R, m, X = equations(t, 12, True)
    return [
        {
            w: M(len(J), 1, [x[j] for j in J])
            for (w, op), J in X.items()
            if op == "cut" and any(x[j] for j in J)
        }
        for x in solve(R, m, True)
    ]


def vertical(t):
    for i in range(len(t)):
        for j in range(i + 1, len(t)):
            u = tuple(x - int(k in (i, j)) for k, x in enumerate(t))
            if all(x >= y for x, y in zip(u, u[1:])):
                yield tuple(x for x in u if x), i, j


@cache
def mark(r, t, i, j, b):
    # Sym^{k-1} times the exterior pair, put b-1 ordinary legs between the pair.
    h = len(next(iter(paths(r, t)))) - b + 1
    Y = defaultdict(Q)
    for w, f in paths(r, t).items():
        Y[w + (i, j)] = f
        if (t + (0, 0))[i] != (t + (0, 0))[j]:
            Y[w + (j, i)] = -f
    for z in range(h + b - 2, h - 1, -1):
        Z = defaultdict(Q)
        for w, f in Y.items():
            v = middle(r, w[:z])
            p, q = w[z : z + 2]
            d = content(v, q) - content(v, p) + int(p == q)
            Z[w] += f / d
            if abs(d) > 1:
                Z[w[:z] + (q, p) + w[z + 2 :]] += f * (1 - Q(1, d))
        Y = Z
    H = defaultdict(Q)
    for w, f in Y.items():
        v = middle(r, w[: h + 1])
        u = middle(r, w)
        if horizontal(r, v) and horizontal(v, u):
            H[v] += f
    return {v: c for v, c in H.items() if c}


@cache
def looprules(k):
    g = defaultdict(Q)
    for a in range(1, k + 1):
        b = k + 1 - a
        for i, j in product(range(2), repeat=2):
            for (l, x), (h, y) in product(
                loop.basis(a, i, 1 - j), loop.basis(b, j, 1 - i)
            ):
                v = loop.factor(local.spin(l), local.spin(h)).get(0, 0)
                if v:
                    g[l, h] -= rat(v * x * y) * 2 * a * b * local.pm(i)
    return {m: z for m, z in g.items() if z}


class Full:
    def __init__(self, t, n):
        self.t = t
        self.inputs, self.n = offset(
            {(op, w, s, i): basis(w, s)[0] for op, w, s, i in oddinputs(t, n)}
        )
        stamp(
            "columns",
            len(self.inputs),
            self.n,
            sum(len(v) for k, v in self.inputs.items() if k[0] == "cut"),
        )
        self.rows = {}
        self.terms = 0

    def emit(self, index, col, A, h):
        if not h:
            return
        if index not in self.rows:
            self.rows[index] = [{} for _ in range(A.nrows())]
        dest = self.rows[index]
        assert A.ncols() == len(col) and A.nrows() == len(dest)
        for row, r in enumerate(dest):
            for x, k in enumerate(col):
                z = A[row, x]
                if z:
                    q = z * h
                    if k in r:
                        r[k] += q
                    else:
                        r[k] = q
                        self.terms += 1

    def pair(self, w, s, u, i, j, col, A, h):
        t = self.t
        if i[1] == "C":
            assert j[1] == "A"
            for v in parents(t, i):
                if s not in parents(v, j):
                    continue
                a = exchange(s, u, t, v, i, j)
                if a:
                    self.pair(w, s, v, j, i, col, A, h * a)
            return
        if i[1] == "A":
            assert j[1] == "C"
            p = add(w, i)
            e = pull(p, u, i)
            if s in e:
                self.emit((p, u, j), col, e[s][1] * A, h)
            return
        assert i[1] in "BD" and j[1] in "BD"
        if i <= j:
            self.emit((w, s, u, i, j), col, A, h)
        if i >= j:
            for r in parents(t, i):
                if s not in parents(r, j):
                    continue
                f = exchange(s, u, t, r, i, j)
                if f:
                    self.emit((w, s, r, j, i), col, A, -h * f)

    def odd(self, w, s, i, col, op):
        t = self.t
        C = eye(len(col))
        if op == "cut":
            # All three traceless shifts, using a final spin-one marker.
            for (a, o), v in action(i, "O"):
                target = (t[0], 1)
                y = add(w, a)
                m = pull(y, target, a)
                if s in m:
                    self.emit(
                        ("constraint", y),
                        col,
                        m[s][1],
                        rat(v) * embed(s, target, t, a, o, i),
                    )
        sign = 1 if op == "cut" else -1
        for u, v in action(i, op):
            h = sign * rat(v)
            if len(u) == 1:
                self.emit((w, s, u[0]), col, C, h)
            else:
                a, b = u
                for r in parents(t, b):
                    if s not in parents(r, a):
                        continue
                    f = embed(s, r, t, a, b, i)
                    if f:
                        self.pair(w, s, r, a, b, col, C, h * f)
        for j in sorted(set(w)):
            Z = act(j, op)
            if not Z:
                continue
            q = remove(w, j)
            b = pull(w, s, j)
            for u, z in Z.items():
                h = z * w.count(j) * sign
                if not h:
                    continue
                if len(u) == 1:
                    for r, (E, D) in b.items():
                        self.pair(q, r, s, u[0], i, col, E, h)
                else:
                    l, o = u
                    p = add(q, l)
                    for r in parents(s, o):
                        if not basis(p, r)[0]:
                            continue
                        e = pull(p, r, l)
                        for v in b.keys() & e.keys():
                            f = h * embed(v, r, s, l, o, j)
                            if f:
                                self.pair(p, r, s, o, i, col, e[v][1] * b[v][0], f)

    def spectators(self):
        t = self.t
        n = self.n
        for k in (2, 4):
            for u, i, j in vertical(t[0]):
                for a in cuts(u, k - 1):
                    s = (a, 0)
                    for X in scalar(s):
                        c = range(n, n + 1)
                        n += 1
                        for (l, h), v in looprules(k).items():
                            for b, m in mark(a, u, i, j, h[0]).items():
                                g = (b, local.spin(h))
                                assert s in parents(g, l) and g in parents(t, h)
                                for w, A in X.items():
                                    self.pair(w, s, g, l, h, c, A, m * v)
        return n - self.n

    def build(self):
        k = self.spectators()
        stamp("spectators", k, len(self.rows), self.terms)
        for ix, ((op, w, s, i), col) in enumerate(self.inputs.items()):
            self.odd(w, s, i, col, op)
            if ix % 100 == 99:
                stamp("built", ix, op, col.stop, self.terms, len(self.rows))
            if ix % 25 == 24:
                if resource.getrusage(resource.RUSAGE_SELF).ru_maxrss > 1550000000:
                    pull.cache_clear()
                if resource.getrusage(resource.RUSAGE_SELF).ru_maxrss > 3700000000:
                    raise MemoryError()
        stamp("done", self.n, k, self.terms)
        return k

    def write(self, k, name):
        N = 0
        nn = 0
        bits = 0
        with open(name, "w") as f:
            f.write(f"{self.n} {k}\n")
            for z in self.rows.values():
                for a in z:
                    if not any(a.values()):
                        continue
                    m = lcm(*(int(v.denominator) for v in a.values()))
                    R = {i: int(v * m) for i, v in a.items() if v}
                    u = gcd(*R.values())
                    if u > 1:
                        R = {i: x // u for i, x in R.items()}
                    bits = max(bits, max(abs(v).bit_length() for v in R.values()))
                    N += 1
                    nn += len(R)
                    f.write(
                        str(len(R))
                        + " "
                        + " ".join(f"{i} {x}" for i, x in R.items())
                        + "\n"
                    )
        stamp("matrix", name, self.n, k, N, nn, bits)


if __name__ == "__main__":
    s = sys.argv[1]
    A = Full((tuple(ord(i) - 64 for i in s), 0), 12)
    k = A.build()
    A.write(k, sys.argv[2])
