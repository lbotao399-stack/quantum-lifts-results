"""Two tests on traceless diagonal letters for the lower-degree kernels."""

import numpy as np
import flint
import algebra as A


def wedge(x, y):
    z = {}
    for a, c in x.items():
        for b, d in y.items():
            if a & b:
                continue
            sign = A.sg(
                sum((b & ((1 << i) - 1)).bit_count() for i in range(3) if (a >> i) & 1)
            )
            z[a | b] = z.get(a | b, 0) + c * d * sign
    return {i: c % A.P for i, c in z.items()}


def point(samples, seed):
    rng = np.random.default_rng(seed)
    ans = {}
    for i in range(1, 8):
        a = {}
        for x in range(8):
            if x.bit_count() != i.bit_count() - 1:
                continue
            r = rng.integers(0, A.P, (A.N, samples), dtype=np.int64)
            r[-1] = -r[:-1].sum(axis=0) % A.P
            a[x] = r
        ans[i] = a
    return ans


def expanded(X, initial, t):
    from collections import Counter

    slots = [1 << i for i in range(3) for _ in range(initial[i])]
    terms = {tuple(slots): 1}
    for i in reversed(t):
        new = Counter()
        for word, c in terms.items():
            before = 0
            for j, x in enumerate(word):
                if not x & (1 << i):
                    sign = A.sg(before + (x >> (i + 1)).bit_count())
                    new[word[:j] + (x + (1 << i),) + word[j + 1 :]] += c * sign
                before += x.bit_count() - 1
        terms = new
    out = Counter()
    for word, n in terms.items():
        u = {0: 1}
        for x in word:
            u = wedge(u, X[x])
        for k, v in u.items():
            out[k] += n * v.sum(axis=0)
    return {i: c % A.P for i, c in out.items()}


def oddprod(p, q):
    # Degree-one times degree-two coefficient in the exterior volume form.
    return (p[1] * q[6] - p[2] * q[5] + p[4] * q[3]) % A.P


def pair(p, q):
    return {
        x + y: (p[x] * q[y] - p[y] * q[x]) % A.P for x, y in ((1, 2), (1, 4), (2, 4))
    }


def differentiated(X, initial, t):
    # Differentiate the three-variable power monomial on one diagonal entry.
    def mon(*indices):
        v = list(initial)
        a = 1
        for i in indices:
            if not v[i]:
                return 0
            a *= v[i]
            v[i] -= 1
        for i, power in enumerate(v):
            for _ in range(power):
                a = a * X[1 << i][0] % A.P
        return a

    def dx(i, j):
        return {k: A.sg(j > i) * u for k, u in X[(1 << i) | (1 << j)].items()}

    def tr(v):
        return {k: x.sum(axis=0) % A.P for k, x in v.items()}

    if not t:
        return tr({0: mon()})
    if len(t) == 1:
        i = t[0]
        return tr(
            {
                k: sum(mon(slot) * dx(i, slot)[k] for slot in range(3) if slot != i)
                % A.P
                for k in (1, 2, 4)
            }
        )
    i, j = t
    ans = {k: 0 for k in (3, 5, 6)}
    for slot in range(3):
        if slot == j:
            continue
        if slot != i:
            s = A.sg((slot > j) + (slot > i) + (j > i))
            for k in ans:
                ans[k] += s * mon(slot) * X[7][k]
        for m in range(3):
            if m == i:
                continue
            for k, v in pair(dx(i, m), dx(j, slot)).items():
                ans[k] += mon(m, slot) * v
    return tr({k: c % A.P for k, c in ans.items()})


def volume(u, v):
    # Dot and determinant, without the bit-mask exterior product.
    scalar = 1
    one = []
    two = []
    for i in u:
        if A.ks[i] == 0:
            scalar = scalar * v[i][0] % A.P
        elif A.ks[i] == 1:
            one.append(v[i])
        else:
            two.append(v[i])
    if len(one) == 3:
        x, y, z = one
        c = (
            x[1] * ((y[2] * z[4] - y[4] * z[2]) % A.P)
            - x[2] * ((y[1] * z[4] - y[4] * z[1]) % A.P)
            + x[4] * ((y[1] * z[2] - y[2] * z[1]) % A.P)
        ) % A.P
    else:
        assert len(one) == len(two) == 1
        c = oddprod(one[0], two[0])
    return c * scalar % A.P


def matrix(w, r):
    samples = r + 12
    X = point(samples, 2377 if A.other else 641)
    method = differentiated if A.other else expanded
    v = [method(X, A.alpha(g, t), t) for g, t in A.G]
    a = A.basis(w, 3)
    Z = np.zeros((len(a), samples), np.int64)
    for i, u in enumerate(a):
        if A.other:
            Z[i] = volume(u, v)
        else:
            z = {0: 1}
            for h in u:
                z = wedge(z, v[h])
            Z[i] = z[7]
    return flint.nmod_mat(samples, len(a), Z.T.reshape(-1).tolist(), A.P)


def validate():
    X = point(11, 333)
    for g, t in A.G:
        a = expanded(X, A.alpha(g, t), t)
        b = differentiated(X, A.alpha(g, t), t)
        for k in set(a) | set(b):
            assert np.all((a.get(k, 0) - b.get(k, 0)) % A.P == 0)
    # Compare the redundant translates in the
    # chosen generator basis to the same calculation before projection.
    for i, (g, t) in enumerate(A.G):
        for j in range(3):
            W = expanded(X, A.alpha(g, t), (j,) + t)
            for h, n in A.act(i, j):
                w, u = A.G[h]
                for k, y in expanded(X, A.alpha(w, u), u).items():
                    W[k] = (W.get(k, 0) - n * y) % A.P
            assert all(np.all(y == 0) for y in W.values())


def run(n, prime, other):
    A.configure(n, prime, other)
    validate()
    T, K = A.T, A.K
    L, m = A.product_map(T, K)
    d = A.dims(n)
    image = A.Rows()
    for g, (v, u) in enumerate(A.G):
        if u:
            continue
        w = A.sub(T, v)
        if min(w) < 0 or w not in WEIGHTS[n]:
            continue
        rank = d[w, K]
        a = A.basis(w, K)
        B = matrix(w, rank)
        assert B.rank() == rank
        Z = np.zeros((len(a), m), np.int64)
        for i, e in enumerate(a):
            h, s = A.times(g, e)
            if s:
                for j, y in L[h].items():
                    Z[i, j] = s * y % A.P
        C = flint.nmod_mat(len(a), m, Z.reshape(-1).tolist(), A.P)
        if other:
            # Eliminate the evaluation columns and keep the residual
            # product coordinates. All old coordinates precede new ones.
            J = flint.nmod_mat(
                len(a),
                B.nrows() + m,
                np.concatenate(
                    (np.array(B.transpose().tolist(), dtype=np.int64), Z), axis=1
                )
                .reshape(-1)
                .tolist(),
                A.P,
            )
            U, total = J.rref()
            for i in range(rank, total):
                assert all(not U[i, j] for j in range(B.nrows()))
                image.add(
                    {
                        j: int(U[i, B.nrows() + j])
                        for j in range(m)
                        if U[i, B.nrows() + j]
                    }
                )
        else:
            H, q = B.nullspace()
            assert q == len(a) - rank and (B * H).rank() == 0 and H.rank() == q
            z = H.transpose() * C
            for i in range(z.nrows()):
                image.add({j: int(z[i, j]) for j in range(m) if z[i, j]})
        print(
            "relation",
            w,
            "free",
            len(a),
            "diagonal",
            rank,
            "cumulative rank",
            len(image.rows),
            flush=True,
        )
    assert len(image.rows) == {3: 2, 4: 19}[n]


WEIGHTS = {
    3: [(4, 4, 2), (4, 4, 1)],
    4: [(6, 4, 2), (6, 4, 1), (5, 4, 3), (5, 4, 2), (5, 4, 1)],
}
if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for n in (3, 4):
        for p, reverse in ((1000003, False), (1000033, True)):
            assert flint.fmpz(p).is_prime()
            print("SU", n, p, "reverse basis", reverse, flush=True)
            run(n, p, reverse)
