"""Classify the rows of the primitive quotient by two independent conditions."""

from ordered18 import stacked, obstruction
from primary18 import derivative_columns
from products18 import pairs
from short_pairs import gain
from traces18 import WIDTH, echelon, eliminate, rank


def project(v, p):
    return {i % WIDTH: x for i, x in v.items() if i // WIDTH == p}


def projected(r, m, p, hi, finite=False, lower=False):
    _, ks, pi = stacked(r, m, p, hi, finite, carry="all" if p else "top")
    z = [v for y in ks if (v := project(y, p))]
    if lower:
        assert not finite and p == 1 and hi == 3
        # A universal ancestor can start in a finite identity.
        for col in r[0][0].rel:
            y = eliminate(pi, obstruction(m, 0, col))
            if y and (x := project(y, p)):
                z.append(x)
    return z


def add_columns(piv, *batches):
    out = piv.copy()
    for columns in batches:
        for v in columns:
            eliminate(out, v)
    return out


def meet(x, y):
    return rank(x) + rank(y) - rank(x + y)


class Projection:
    def __init__(self, rows, m, p):
        w = rows[p][0]
        ext = projected(rows, m, p, 3, lower=bool(p))
        base = echelon(w.constraints(True) + ext)
        self.z = projected(rows, m, p, 3, True)
        der = [derivative_columns(w, 7, p, True, h) if p else [] for h in range(3)]
        prods = [list(pairs(w, p, h)) for h in range(3)]
        self.den = add_columns(base, der[2], prods[2])
        self.full = self.den.copy()
        dim = 0
        for c in self.z:
            if eliminate(self.full, c, {dim: 1}) is None:
                dim += 1
        assert len(self.full) == len(add_columns(base, self.z))
        assert not gain(echelon(self.z + w.constraints(True)), prods[2] + der[2] + ext)
        self.dim = dim
        self.tree, self.first = (
            self.intersect(projected(rows, m, p, p + j)) for j in (0, 1)
        )
        self.prod0, self.prod1 = (self.intersect(a) for a in prods[:2])
        self.broad = add_columns(self.den, prods[0], der[0])
        assert not self.intersect(der[0])
        assert rank(self.intersect(prods[0] + der[0])) == rank(self.prod0)
        assert rank(self.tree + self.first) == rank(self.tree)
        assert rank(self.prod0 + self.prod1) == rank(self.prod0)
        # Independent codimension test without carried columns.
        assert dim - gain(self.broad, self.z) == rank(self.prod0)
        for h in (0, 1):
            assert dim - gain(add_columns(self.den, prods[h]), self.z) == rank(
                [self.prod0, self.prod1][h]
            )
        self.result = (
            dim,
            rank(self.prod0),
            rank(self.prod1),
            rank(self.tree),
            rank(self.first),
            meet(self.prod0, self.tree),
            meet(self.prod1, self.tree),
            meet(self.prod0, self.first),
            meet(self.prod1, self.first),
        )

    def intersect(self, cols):
        """Image of a span intersected with the surviving subspace, in its quotient."""
        new = self.full.copy()
        return [v for col in cols if (v := eliminate(new, col))]


EXPECTED = {
    (0, -1, 0): (6, 3, 0, 0, 0, 0, 0, 0, 0),
    (0, -1, 1): (13, 6, 3, 4, 4, 3, 3, 3, 3),
    (0, -1, 2): (9, 0, 0, 0, 0, 0, 0, 0, 0),
    (0, -1, 3): (9, 3, 1, 1, 1, 1, 1, 1, 1),
    (0, 1, 1): (3, 0, 0, 3, 1, 0, 0, 0, 0),
    (1, -1, 0): (5, 2, 0, 0, 0, 0, 0, 0, 0),
    (1, -1, 1): (3, 0, 0, 0, 0, 0, 0, 0, 0),
    (1, -1, 3): (2, 1, 0, 0, 0, 0, 0, 0, 0),
}
