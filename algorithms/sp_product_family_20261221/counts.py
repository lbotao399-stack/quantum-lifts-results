"""Stable dimensions at fixed transverse degree six, then finite-colour subtraction."""

from shared import ALG
from collections import Counter
from functools import cache
import itertools, sys

sys.path.insert(0, str(ALG / "so9_window_20261221"))
from audit import weights
from ranks import weyl


def rows(maxrank):
    assert maxrank >= 4
    # Coefficients of the total-degree logarithmic derivative of the stable
    # character. w has the three flavour entries first. The fourth bound in
    # a transverse direction is needed before applying the Weyl factors.
    b = Counter()
    for y in range(2, 2 * maxrank + 7, 2):
        for e in range(4):
            for w, n in weights((y,) + (1,) * e).items():
                t = w[3:] + w[:3] + (e,)
                if sum(w[1:]) > 6 or max(w[1:]) > 4 or w[0] > 2 * maxrank + 2:
                    continue
                for i in range(1, (2 * maxrank + 6) // (y + e) + 1):
                    if sum(w[1:]) * i > 6 or i * e > 3:
                        break
                    b[tuple(i * l for l in t)] += (
                        (y + e) * n * (-1) ** ((i - 1) * sum(w[:3]))
                    )
    by = {}
    for w, n in b.items():
        by.setdefault(w[0:2] + w[3:], []).append((w[2], n))

    @cache
    def count(p, q, x, j, k, e):
        d = p + q + x + j + k
        if d == 0:
            return int(e == 0)
        if d - e < 2 or (d - e) % 2:
            return 0
        m = 0
        for p0, q0, j0, k0, h in itertools.product(
            *(range(i + 1) for i in [p, q, j, k, e])
        ):
            for t, n in by.get((p0, q0, j0, k0, h), ()):
                if t <= x:
                    m += n * count(p - p0, q - q0, x - t, j - j0, k - k0, e - h)
        assert m % d == 0
        return m // d

    for r in range(4, maxrank + 1):
        out = []
        for s, e in [(1, 3), (3, 3), (0, 2), (2, 2), (1, 1), (3, 1)]:
            w = (s, s, 2 * r - s, 3 - s, 3 - s)
            out.append(sum(n * count(*v, e) for v, n in weyl(w).items()))
        if r == 4:
            assert out == [513, 61, 95, 448, 222, 29]
        if r == 5:
            assert out == [1389, 177, 241, 1190, 581, 75]
        incident = [
            sum(out[i : i + 2]) - a
            for i, a in zip((0, 2, 4), (1, 17, 48 if r >= 5 else 47))
        ]
        print(
            "rank",
            r,
            "stable",
            *out,
            "after pairing",
            *incident,
            "middle flavour components",
            incident[1] * (r - 1) * (2 * r - 1),
            flush=True,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    rows(int(sys.argv[1]) if len(sys.argv) > 1 else 10)
