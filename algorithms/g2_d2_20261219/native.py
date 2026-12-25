"""First correction, both contributions to the second residual, and four target tests."""

import hashlib

import numpy as np

from blocks import S, V, W, clear, labels, witness
from colour import P, inv
from field import centre, con, dir1, mm, rank
from first_order import actd, quantum1, tr1
from two import direct


def pairing(X):
    data = witness()
    return centre(
        sum(
            mm(data["dual_" + k].T, v)
            for k, signature in labels.items()
            if (v := X.get(signature)) is not None
        )
    ).astype("b")


def record(name, M):
    a = M.astype("b")
    assert np.array_equal(a, M)
    print(
        name,
        M.shape,
        np.count_nonzero(a),
        hashlib.sha256(a.tobytes()).hexdigest(),
        flush=True,
    )
    return a


def compute():
    data = witness()
    X = con(data["source"])
    v = con(data["correction"])
    assert X.shape == (21557, 1) and v.shape == (110282, 1)
    assert not actd(S, 5, X).any()
    a = quantum1(S, 5, X)
    assert a.shape == (141035, 1) and not centre(a + actd(V, 5, v)).any()
    print("classical closure and first equation passed", flush=True)
    D = direct(S, 5, X)
    I = quantum1(V, 5, v)
    assert D.shape == I.shape == (133802, 1)
    assert tr1((4, 4, 4), (4, 4, 4, 2), V, (5, 5, 5), -2, 3)[1] == 14 * inv(5) % P
    k = 672 * inv(5) % P
    assert k == 34
    Z = centre(I - k * D)
    # The relative coefficient was computed by the ordered fan integrals.
    # Neither term is closed by itself.
    A = actd(W, 4, np.hstack([D, I]))
    assert A.shape == (94184, 2) and rank(A) == 1
    assert A[:, 0].any() and A[:, 1].any() and not centre(A[:, 1] - k * A[:, 0]).any()
    assert not actd(W, 4, Z).any()
    print(
        "rank of classical images",
        rank(A),
        "nonzero rows",
        np.count_nonzero(A[:, 0]),
        flush=True,
    )
    M = pairing({"2222": np.hstack([D, I, Z])})
    print("dual tests D, I, Z", M.tolist(), flush=True)
    assert M[0].tolist() == [29, -121, -103]
    assert M[:, 2].tolist() == [-103, -85, -51, -64]
    np.savez(
        dir1 / "images.npz",
        **{
            key: record(key, vec)
            for key, vec in zip(
                ("source", "correction", "first", "direct", "indirect", "residual"),
                (X, v, a, D, I, Z),
            )
        },
    )
    clear()


def terms():
    with np.load(dir1 / "images.npz") as data:
        return {k: v for k, v in data.items()}


if __name__ == "__main__":
    compute()
