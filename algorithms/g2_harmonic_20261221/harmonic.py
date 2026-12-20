"""Evaluate the unique harmonic lift of the fixed rational class."""

import hashlib
import numpy as np
from blocks import S, total, classical, closed, combine, witness
from form import cols, offsets, size, extra, wick
from field import dir1, mul8


def projection():
    u = np.fromfile(dir1 / "solution.bin", dtype="b").reshape(size, 1)
    assert abs(u.astype(int)).max() <= 125
    V = {x: np.zeros((n, 1), "b") for x, n in total(S, 12).items()}
    for w, c in cols.items():
        V[w][c] = u[offsets[w] : offsets[w] + len(c)]
    V["22223"] = combine(V["22223"], mul8(extra, u[13741:13765]))
    x = witness()["source"]
    A = classical(S, 12, V)
    H = {w: -v for w, v in A.items()}
    H["22222"] = combine(H["22222"], x)
    closed(S, 13, H)
    L = {w: wick(w, v) for w, v in H.items()}
    closed(S, 12, L, transpose=True)
    g = int(x.astype("int64").T.dot(L["22222"]).item()) % 251
    assert (
        g == 134
        and g == sum(int(H[w].astype("int64").T.dot(L[w]).item()) for w in H) % 251
    )
    print("residual norm in the tableau frame", g)
    for w, v in H.items():
        print(w, v.shape, np.count_nonzero(v), hashlib.sha256(v).hexdigest())
    return H


if __name__ == "__main__":
    np.savez(dir1 / "harmonic.npz", **projection())
