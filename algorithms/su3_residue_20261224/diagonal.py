"""Rank upper bounds and exact lift of the ten decisive covectors."""

import numpy as np
from flint import fmpz, nmod_mat
from cartan import lists, order, pair, rows, symmetric, clear
from walls import coefficient, transform
from verify import exact, matrices

PRIME = 1000003


def columns(block, dims, prime=PRIME):
    """Weyl columns in cyclic eigenvectors, transposed for the dual system."""
    D, *d = dims
    vals, a = transform(tuple(d))
    m = np.array([sum(v) for v in vals])
    reps = np.arange(len(vals))
    cols = [
        (x, j)
        for x in range(D // 2 + 1)
        for j in reps[(2 * (m + x) - sum(dims)) % 3 == 0]
        if 2 * x < D or 2 * j <= len(vals) - 1
    ]
    if not cols:
        return np.zeros((0, len(block)), dtype=np.int64)
    x, ir = np.asarray(cols).T
    y, il = np.asarray([(r, s) for k, sg, r, s in block]).T
    B = np.array(
        [[coefficient(D, x, y) for x in range(D // 2 + 1)] for y in range(D + 1)],
        dtype=np.int64,
    )
    scale = np.array([sg * pow(-3, -(len(k[1]) // 2), prime) for k, sg, r, s in block])
    # Product of unscaled coefficients is bounded by 2^25.
    return (
        (B[y[:, None], x[None, :]] * a[il[:, None], ir[None, :]])
        % prime
        * scale[:, None]
        % prime
    ).T


def rref(A, prime=PRIME):
    if not A.size:
        return np.zeros((0, A.shape[1]), dtype=np.int64), []
    m, r = nmod_mat((A % prime).tolist(), prime).rref()
    M = np.array(m.tolist(), dtype=np.int64)[:r]
    return M, np.argmax(M != 0, axis=1).tolist()


def residuals(B):
    # There are twelve free entries before the extra equations are imposed.
    bound = 12
    P = PRIME
    W = sorted(lists(B), key=order, reverse=True)
    assert len(W) == len(set(W)) == 726
    assigned = {}
    constraints = []
    N = 0
    processed = total = unpaired = tail = 0
    for w in W:
        active = order(w)[0] >= B + 2
        if not active and B == 9:
            break
        data, dims = rows(w)
        processed += 1
        total += len(data)
        known = []
        unknown = []
        mat = []
        for row in data:
            key = row[0]
            cen, sm = key
            p = pair(sm)
            if not p:
                if not symmetric(key):
                    unknown.append(row)
                continue
            if not active or len(p) == 1:
                continue
            out = None
            assert sum(map(abs, p.values())) * P < 2**62
            for sm2, v in p.items():
                if sm2 == sm:
                    continue
                # The term order is multiplicative for sorted words at
                # fixed length. Check the actual continuation too.
                assert order(tuple(sorted(cen + sm2))) > order(w)
                val = assigned.get((cen, sm2))
                if val is not None:
                    if out is None:
                        out = -v * val
                    else:
                        out -= v * val
            if out is None or not np.any(out % P):
                continue
            if symmetric(key):
                constraints.append(out % P)
            else:
                assigned[key] = out % P
                known.append(row)
                mat.append(out % P)
        if not unknown and not known:
            continue
        n = len(unknown)
        unpaired += n
        A = columns(unknown + known, dims)
        if not active:
            # In the lower lists only the diagonal blocks are needed.
            assert nmod_mat(A.tolist(), P).rank() == n
            tail += n
            continue
        C = A[:, :n]
        if known:
            assert len(mat) * P**2 < 2**62
            C = np.concatenate([C, A[:, n:] @ np.array(mat)[:, :N] % P], axis=1)
        M, piv = rref(C)
        rank = sum(j < n for j in piv)
        new = n - rank
        for z in M[rank:]:
            constraints.append(np.pad(z[n:], (0, bound - len(z[n:]))))
        if not new and not known:
            continue
        free = sorted(set(range(n)) - set(piv))
        assert N + new <= bound
        for idx, j in enumerate(free):
            val = np.zeros(bound, dtype=np.int64)
            val[N + idx] = 1
            assigned[unknown[j][0]] = val
        for z, j in zip(M[:rank], piv[:rank], strict=True):
            val = np.zeros(bound, dtype=np.int64)
            if known:
                val[:N] = -z[n:]
            if new:
                val[N : N + new] = -z[free]
            if val.any():
                assigned[unknown[j][0]] = val % P
        N += new
    M, piv = rref(np.array(constraints)[:, :N])
    free = sorted(set(range(N)) - set(piv))
    print(
        "B, lists, reflected rows, unpaired rows, tail rows, free, constraints rank:",
        B,
        processed,
        total,
        unpaired,
        tail,
        N,
        len(piv),
        flush=True,
    )
    assert N == 12 and len(piv) == 2
    basis = np.zeros((N, len(free)), dtype=np.int64)
    basis[free, :] = np.identity(len(free), dtype=np.int64)
    basis[piv, :] = -M[:, free] % P
    # Center small integers only as a proposal. Every resulting value
    # is subsequently checked in characteristic zero.
    ans = {}
    for k, z in assigned.items():
        v = (
            z[:N] @ basis % P * pow(3, B + 1 - len(k[1]) // 2, P) + P // 2
        ) % P - P // 2
        if v.any():
            ans[k] = v
    return ans


def run():
    assert fmpz(PRIME).is_prime()
    results = []
    for B in (8, 9):
        values = residuals(B)
        exact(B, values)
        results.append(matrices(B, values))
        clear()
        del values
    assert results[1] == 6 * results[0]
    print("All diagonal, descendant and transport equations passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    run()
