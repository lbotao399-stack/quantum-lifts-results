"""Direct theta differences on every pair and the colour contraction on sl(3)."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import importlib.util

import numpy as np
from flint import fmpz_mat


spec = importlib.util.spec_from_file_location(
    "ordered",
    Path(__file__).resolve().parents[1] / "g2_d2_20261219/checks/components.py",
)
ordered = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ordered)

weights = {
    (1, 2): (1,),
    (1, 3): (-1, -1),
    (2, 2): (2, 2),
    (2, 3): (1, -2, 1),
    (3, 3): (-1, -3, -3, -1),
}


def projected(x, y):
    n = len(x) + len(y) - 3
    if n < 0:
        return {}
    out = Counter()
    bs = tuple(tuple((k, 0) for k in t) for t in (x, y))
    for h, z in ordered.averages(bs):
        triple = tuple(i for i, j in z[n:])
        if set(triple) != {0, 1, 2}:
            continue
        for i, f in enumerate(weights[len(x), len(y)]):
            for e, d, g in ordered.omega(1):
                p = ((d[0], 1),) + z[:i]
                q = ((g[0], 2),) + z[i:n]
                v, (u, w) = ordered.component([p, q])
                out[(0, 1), u, w] += (
                    h * ordered.sign(ordered.inversions(triple)) * e * f * v
                )
    return {k: v for k, v in out.items() if v}


def components():
    tests = entries = active = 0
    for i, j in combinations_with_replacement((1, 2, 3), 2):
        for x, y in product(combinations(range(3), i), combinations(range(3), j)):
            N = ordered.native((x, y))
            P = projected(x, y)
            assert P == N, (x, y, P, N)
            tests += 1
            active += bool(N)
            entries += len(N)
    assert (tests, active, entries) == (34, 16, 82)
    print(
        "Nondecreasing input sizes",
        tests,
        "active",
        active,
        "labelled entries",
        entries,
    )


def colours():
    # Divide the supplied trace pairing by its scalar just for this
    # integer identity. Both sides contain its inverse once.
    E = np.eye(9, dtype=np.int64).reshape(3, 3, 3, 3)
    B = [E[i, j] for i in range(3) for j in range(3) if i != j]
    B += [E[0, 0] - E[1, 1], E[1, 1] - E[2, 2]]
    G = np.array([[np.trace(x @ y) for y in B] for x in B])
    H = np.zeros_like(G)
    H[:6, :6] = 3 * G[:6, :6]
    H[6:, 6:] = [[2, 1], [1, 2]]
    assert np.array_equal(H @ G, 3 * np.eye(8, dtype=np.int64))

    def adjoint(a):
        columns = np.array([[np.trace(x @ (a @ y - y @ a)) for y in B] for x in B])
        assert not (H @ columns % 3).any()
        return H @ columns // 3

    D = [adjoint(t) for t in B]
    C = sum(H[i, j] * (x @ y) for i, x in enumerate(D) for j, y in enumerate(D))
    assert np.array_equal(C, 18 * np.eye(8, dtype=np.int64))
    K = sum(H[i, j] * np.kron(x, y) for i, x in enumerate(D) for j, y in enumerate(D))
    identity = np.eye(64, dtype=np.int64)
    T = identity.reshape(8, 8, 64).transpose(1, 0, 2).reshape(64, 64)
    assert np.array_equal(T @ K, K @ T)
    ranks = {}
    for x, y in ((0, 0), (1, 1), (3, 0), (2, 2)):
        q = x * x + y * y + x * y + 3 * x + 3 * y - 18
        ranks[q] = tuple(
            64
            - fmpz_mat(
                np.vstack([K - q * identity, T - sign * identity]).tolist()
            ).rank()
            for sign in (1, -1)
        )
    assert ranks == {-18: (1, 0), -9: (8, 8), 0: (0, 20), 6: (27, 0)}
    assert sum(a + b for a, b in ranks.values()) == 64
    print("Colour difference, symmetric and antisymmetric dimensions", ranks)


if __name__ == "__main__":
    components()
    colours()
