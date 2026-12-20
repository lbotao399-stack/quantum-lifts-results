"""Target duals, three-jet transfers, products, and the two neighbouring chain groups."""

import numpy as np

from blocks import (
    W,
    apply,
    clear,
    closed,
    combine,
    key,
    labels,
    pack,
    parse,
    rowcol,
    total,
    verify_diagonal,
    witness,
    zero,
)
from field import Kernel, centre, con, dir1, invf, kernel, mm, mul8, rank
from linear import indices, sortedpivot
from native import pairing, terms
from products import F, back, check, clearcup, loadprod
from ranks import upper
from young import wr


def check_high():
    # The three pivot groups are triangular in the order 5, 33, 24.
    def sample(x, y):
        matrix = Kernel(pack(W, x, y))
        q = np.sort(
            np.random.default_rng(143).choice(
                matrix.n, min(matrix.n, int(matrix.m * 1.4)), replace=False
            )
        )
        return matrix.at(np.arange(matrix.m), q)

    for y, xs, r in [
        ("5", ["25"], 165),
        ("33", ["233", "34"], 7387),
        ("24", ["224"], 7731),
    ]:
        M = np.hstack([sample(x, y) for x in xs])
        i, j, B = sortedpivot(M)
        assert len(i) == r and np.array_equal(
            mul8(B, M[np.ix_(i, j)]), np.eye(r, dtype="b")
        )
        print("high minor", y, r, flush=True)


def target_inputs():
    data = witness()
    dual = {v: data["dual_" + k] for k, v in labels.items()}
    closed(W, 11, dual, transpose=True)
    check_high()
    X = zero(total(W, 11)["2223"], 144)
    X[data["free_rows"], data["free_cols"]] = data["free_values"]
    assert not X[rowcol(indices(key(W, "2223", "223")))[1]].any()
    A = pack(W, "2223", "223")
    _, d, R = verify_diagonal(W, "2223", "223", [83402], apply(A, X))
    X = combine(X, d)
    assert not R.any() and not apply(A, X).any()
    B = pack(W, "2223", "2222")
    _, Y, L = verify_diagonal(W, "22222", "2222", [68464], apply(B, X))
    K = kernel(con(L), free=True)
    assert K.shape == (144, 80)
    assert not mul8(L, K).any()
    print(
        "transfers",
        144 - K.shape[1],
        "total",
        68464 + 83402 + 64 + 7731 + 7387 + 165,
        flush=True,
    )
    originals = {"2223": mul8(X, K[:, :6]), "22222": mul8(Y, K[:, :6])}
    images = {
        wr(w): x
        for w, x in F(W, 11, {parse(w): x for w, x in originals.items()}).items()
    }
    cols = {
        k: np.hstack([originals.get(k, zero(n, 6)), images[k]])
        for k, n in total(W, 11).items()
    }
    closed(W, 11, cols)
    np.savez(dir1 / "columns.npz", **cols)
    back.cache_clear()
    clearcup()
    clear()


def target_products():
    assert check(W, 12, "M")
    cols = loadprod(W, 12, "M")
    assert all(x.shape[1] == 56 for x in cols.values())
    C = {k: v[:, [1, 3, 6, 11]] for k, v in cols.items()}
    M = pairing({wr(w): v for w, v in C.items()})
    assert rank(con(M)) == 4
    Y = F(W, 12, C)
    assert not pairing({wr(w): v for w, v in Y.items()}).any()
    closed(W, 12, {wr(w): np.hstack((v, Y[w])) for w, v in C.items()})
    Z = terms()["residual"]
    p = pairing({"2222": Z})
    H = mm(invf(con(M)), p)
    assert H.ravel().tolist() == [32, -107, 125, 0]
    assert np.array_equal(mm(M, H), p)
    print(
        "target pairing",
        M.tolist(),
        "coordinates",
        H.astype(int).ravel().tolist(),
        flush=True,
    )
    # Independent polynomial check on both raw terms.
    data = terms()
    X = {(2,) * 4: np.hstack([Z, data["direct"], data["indirect"]])}
    v = np.zeros((4, 3))
    for i, c in enumerate((53, 65, 46, 59, 209, 130, 1)):
        if i:
            X = F(W, 12, X)
        E = pairing({wr(w): q for w, q in X.items()})
        if i:
            assert not E[:, 0].any()
        v = centre(v + c * con(E))
    print("polynomial pairing", v.astype(int).tolist(), flush=True)
    assert v[0].tolist() == [63, -81, 70]
    r = upper(W)
    assert 167213 + r + 4 == sum(total(W, 12).values())
    print("target rank bounds", 167213, r, flush=True)
    clearcup()
    back.cache_clear()
    clear()
