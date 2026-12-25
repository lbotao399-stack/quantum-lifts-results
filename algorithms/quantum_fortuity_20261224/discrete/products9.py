"""Independent products in the stable primary space and the residual flavour test."""

from collections import Counter
from itertools import permutations
from birth import substitute
from census import clear
from fermat import action, character, tree
from leigh import derivative, multiply
from ordered18 import spaces
from primary18 import derivative_columns
from short_pairs import gain
from traces18 import reverse, flip, integral, echelon, eliminate, rank
from twined import PHASES
from lower import cycles, boundaries, project


def lift(a, s):
    """Undo the two coinvariant projections before multiplying factors."""
    ans = Counter()
    for v in (a, substitute(a, (1, 0, 2))):
        for k, c in v.items():
            ans[k] += c
            z, t = reverse(k)
            ans[z] += s * t * c
    ans = {k: c for k, c in ans.items() if c}
    assert not action(ans, 4, tree)
    return ans


def products():
    left = cycles((3, 1, 0), 4, -1)
    (right,) = cycles((3, 0, 1), 2, 1)
    assert len(left) == 11
    return [multiply(lift(a, -1), lift(right, 1)) for a in left]


def product_ranks(cols, finite):
    # Restrict to the three diagonal phases and to one of each exchanged pair.
    # Move the latter into a common word basis but keep their coordinates separate.
    out = [{} for _ in cols]
    pieces = []
    for ph in PHASES:
        u, w = spaces(-1, ph, 6)[1]
        den = echelon(
            w.constraints(finite)
            + [integral(w.proj(tree(a, 4))) for a in u.v]
            + derivative_columns(w, 7, 1, finite, 0)
        )
        orders = (
            [(0, 1, 2)]
            if ph != (1, 2, 0)
            else [o for o in permutations(range(3)) if o.index(0) < o.index(1)]
        )
        for order in orders:
            batch = []
            for j, col in enumerate(cols):
                a = {
                    k: c
                    for k, c in col.items()
                    if tuple(character(k)[i] for i in order) == ph
                }
                # The old flavour i is sent to the new position of i.
                z = substitute(a, tuple(order.index(i) for i in range(3)))
                x = w.proj(z)
                batch.append(x)
                for k, c in x.items():
                    out[j][ph, order, k] = c
            pieces.append(gain(den, batch))
    assert pieces == [2, 3, 0, 2, 2, 2]
    # Before reduction, verify disjoint support and joint rank.
    assert rank(out) == len(cols)
    # Distinct factors have disjoint support in the six blocks.
    assert all(len({(ph, o) for ph, o, k in v}) == 1 for v in out)
    assert sum(pieces) == len(cols)
    return pieces


def charged(v):
    labels = {character(k)[0] == character(k)[1] for k in v}
    assert len(labels) == 1
    return not labels.pop()


def scalar_factor(w, y):
    # Only the zero-dot and one-dot-pair rows can be charged here.
    d, p, m = w
    assert p == m and p <= 1
    den = boundaries(w, y, 1).copy()
    if p:
        for i in (1, 2):
            for a in cycles((d, p - int(i == 1), m - int(i == 2)), y, 1):
                eliminate(den, integral(project(derivative(a, i), 1)))
    cols = [[], []]
    for v in cycles(w, y, 1):
        a = Counter(v)
        if p:
            for k, c in v.items():
                r, f = flip(k)
                a[r] -= f * c
        cols[charged(v)].append(integral(project(a, 1)))
    return [gain(den, u) for u in cols]


def run():
    check = [
        scalar_factor(w, y) for w, y in (((3, 0, 0), 3), ((6, 0, 0), 5), ((3, 1, 1), 4))
    ]
    print("Positive sign factors, D-neutral and charged", check)
    # Pure-ghost rows are automatically neutral, including the other level-six factor.
    assert check == [[1, 0], [4, 0], [2, 0]]
    cols = products()
    for finite in (False, True):
        print(
            "Level-nine products modulo tree boundaries and translations, finite",
            finite,
            product_ranks(cols, finite),
            flush=True,
        )
    clear()


if __name__ == "__main__":
    run()
