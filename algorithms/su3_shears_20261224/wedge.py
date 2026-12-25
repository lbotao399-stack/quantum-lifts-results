"""Two independent three-colour checks for the first-ghost coefficient."""

from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import sys

from flint import fmpz_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "su3_lower_20261224"))
from direct import BASIS, ad  # noqa: E402


def trace_pair(x, y):
    v = x * y
    return sum(v[i, i] for i in range(3))


def run():
    labels = range(len(BASIS))
    assert len(BASIS) == 8
    pairs = list(product(labels, repeat=2))
    triples = list(combinations(labels, 3))
    gram = fmpz_mat([[trace_pair(x, y) for y in BASIS] for x in BASIS])
    assert gram.rank() == 8
    cartan = {
        (i, j, k): trace_pair(BASIS[i], ad(BASIS[j], BASIS[k]))
        for i, j, k in product(labels, repeat=3)
    }
    # A column (i,j) sends basis element i to basis element j.
    wedge = fmpz_mat(
        [
            [
                (i == x) * cartan[j, y, z]
                + (i == y) * cartan[j, z, x]
                + (i == z) * cartan[j, x, y]
                for i, j in pairs
            ]
            for x, y, z in triples
        ]
    )
    sym = fmpz_mat(
        [
            [(i == x) * gram[j, y] + (i == y) * gram[j, x] for i, j in pairs]
            for x, y in combinations_with_replacement(labels, 2)
        ]
    )
    jacobi = fmpz_mat([[cartan[v, i, j] for v in labels] for i, j in pairs])
    # Convert the second index of the trilinear form by the inverse trace form.
    inv = gram.inv() * 3
    assert all(v.q == 1 for v in inv.entries())
    sharp = fmpz_mat(
        [[int(inv[j, k]) if i == h else 0 for h, k in pairs] for i, j in pairs]
    )
    inner = sharp * jacobi
    assert inner.rank() == 8
    assert wedge * inner == fmpz_mat(56, 8)
    assert sym * inner == fmpz_mat(36, 8)
    merged = fmpz_mat(wedge.tolist() + sym.tolist())
    assert wedge.rank() == merged.rank() == 56
    print(
        "Bracket wedge, augmented by the symmetric part, inner directions:",
        wedge.rank(),
        merged.rank(),
        inner.rank(),
    )

    # Differentiate the wedge equation one more time without symmetry assumptions
    # on the first derivative. Only the two scalar derivatives are interchanged.
    pos = {ij: n for n, ij in enumerate(pairs)}
    deriv = [
        (i, h, j) for i, h in combinations_with_replacement(labels, 2) for j in labels
    ]
    second = fmpz_mat(
        [
            [
                wedge[r, pos[h, j]] if q == i else wedge[r, pos[i, j]] if q == h else 0
                for i, h, j in deriv
            ]
            for q in labels
            for r in range(len(triples))
        ]
    )
    assert second.rank() == second.ncols() == 288
    print(
        "Differentiated wedge, rows, unknowns, rank:",
        second.nrows(),
        second.ncols(),
        second.rank(),
    )

    # A mixed Hessian skew in the two colour directions cannot depend
    # further on the first scalar. Test the differentiated symmetry equations.
    pos3 = {v: i for i, v in enumerate(deriv)}
    mixed = fmpz_mat(288, 288)
    for row, (i, h, j) in enumerate(deriv):
        for u, v in ((i, h), (h, i)):
            col = pos3[min(u, j), max(u, j), v]
            mixed[row, col] += 1
    assert mixed.rank() == 288
    assert abs(int(mixed.det())) == 2**120
    print(
        "Differentiated mixed symmetry rank, absolute determinant:",
        mixed.rank(),
        "2^120",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    run()
