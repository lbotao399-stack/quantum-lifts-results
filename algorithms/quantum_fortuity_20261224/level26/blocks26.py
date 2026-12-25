"""Universal tree and correction matrices in the cubic theory at parameter eight."""

from collections import defaultdict

from flint import fmpq

from couplings import add
from exact26 import clear_denominators, combination, kernel, reduce_column, tree_pivots
from leigh import deg, split
from relations26 import remaining
from spaces26 import groups, identities_at
from traces18 import WIDTH, eliminate, integral, primitive
from triangle import one
from words22 import clear, project_column

STRIDE = 1000000
assert STRIDE % WIDTH == 0


def convert(column, names, offset=0):
    return {names.setdefault(w, offset + len(names)): x for w, x in column.items()}


def slots(v):
    # This excludes the two-loop kernel, and also nine slots on four letters.
    return sum(sorted((deg[k] for t in v for k, _, _ in t), reverse=True)[:3])


def tree(phase, sign, p):
    """All boundaries, then complements with witnesses for the outgoing image."""

    def assemble(length, skip):
        names, cols, rows = {}, [], []
        for vs in groups(phase, sign, p, length):
            for v in vs:
                if skip is not None:
                    if v in skip:
                        continue
                    assert slots(v) < 6
                    cols.append(v)
                col = convert(project_column(split(v, 8, None, 1), p, sign), names)
                rows.append(clear_denominators(col))
        piv, cycles = tree_pivots(rows, names, skip is not None)
        if skip is None:
            return {k for k, j in names.items() if j in piv}
        return cols, names, piv, cycles

    skip = assemble(10 - p, None)
    cols, names, piv, cycles = assemble(11 - p, skip)
    print(
        "Tree row",
        p,
        "input,incoming,outgoing,cohomology",
        len(cols) + len(skip),
        len(skip),
        len(piv),
        len(cycles),
        flush=True,
    )
    return cols, names, piv, cycles


def triangle(v, p, sign, names):
    z = convert(project_column(one(v, 8, None, 1), p, sign), names)
    return {j: fmpq(x.numerator, x.denominator) for j, x in z.items()}


def first_cycles(leading_words, sign, names, piv):
    """d1 on tree cohomology. Retain independent images and a basis of solutions."""
    images, residuals, primitives = [], [], []
    for col in leading_words:
        y = {}
        for w, x in col.items():
            add(y, x, triangle(w, 1, sign, names))
        r, b = reduce_column(piv, y, witness=True)
        images.append(y)
        residuals.append(r)
        primitives.append(b)
    clear()
    independent = []
    span = {}
    solves = []
    for i in sorted(range(len(images)), key=lambda i: len(residuals[i])):
        w, scale = clear_denominators(residuals[i])
        dep = eliminate(span, w, {i: scale})
        if dep is None:
            independent.append(images[i])
        else:
            assert not combination(residuals, dep)
            solves.append(primitive(integral(combination(primitives, dep))))
    assert len(independent) + len(solves) == len(images)
    print("First image and kernel", len(independent), len(solves), flush=True)
    return independent, solves


def new_corrections(phase, sign, names, piv, first):
    """Reduce output identities modulo tree columns and solve for preimages.

    Put the identity columns first. A relation using only these gives a
    correction freedom. A nonzero first-image part gives a new candidate
    from the undotted row which failed at first order before identities.
    """
    ids, ix, data = remaining(phase, sign, 1)
    words = list(ix)
    cols = [convert({words[i]: x for i, x in u.items()}, names) for u in ids]
    m = len(cols)
    cols.extend(first)
    scaled = [clear_denominators(reduce_column(piv, z)[0]) for z in cols]
    ys = kernel([z for z, _ in scaled])
    extra, postponed = [], []
    for y in ys:
        v = combination(cols, {j: c * scaled[j][1] for j, c in y.items()})
        r, x = reduce_column(piv, v, witness=True)
        assert not r
        if max(y) < m:
            assert x and v
            extra.append(primitive(integral(x)))
        else:
            postponed.append(primitive(integral(x)))
    print(
        "Additional first corrections and first matches",
        len(extra),
        len(postponed),
        flush=True,
    )
    return extra, postponed, data


class Tail:
    """Eliminate both final rows, preserving the filtration and exact coefficients."""

    def __init__(self, phase, sign):
        self.phase, self.sign = phase, sign
        self.names = {2: {}, 3: {}}
        self.pivots = {}
        self.ranks = []

    def position(self, u, p):
        a = convert(u, self.names[p], p * STRIDE)
        assert len(self.names[p]) < STRIDE
        return a

    def column(self, v, p):
        return self.position(project_column(v, p, self.sign), p)

    def reduce(self, z):
        return reduce_column(self.pivots, z)[0]

    def build(self):
        # Column elimination always picks a row-two pivot before row three.
        for p in (3, 2):
            total = 0
            for vs in groups(self.phase, self.sign, p, 11 - p):
                rows = []
                for w in vs:
                    assert slots(w) < 6
                    u = self.column(split(w, 8, None, 1), p)
                    v = self.column(one(w, 8, None, 1), p + 1) if p == 2 else {}
                    rows.append((len(u), len(v), integral(u | v)))
                for _, __, z in sorted(rows, key=lambda t: t[:2]):
                    eliminate(self.pivots, z)
                total += len(rows)
            self.ranks.append(len(self.pivots))
            print(
                "Combined through row",
                p,
                "input,rank",
                total,
                len(self.pivots),
                flush=True,
            )

    def apply(self, cols, combinations):
        """Transpose the combinations, computing each shared triangle only once."""
        indices = defaultdict(list)
        for i, y in enumerate(combinations):
            for j, c in y.items():
                indices[j].append((i, c))
        result = [{} for _ in combinations]
        factor = 24 * 8**4
        for k, j in enumerate(sorted(indices)):
            z = self.column(one(cols[j], 8, None, 1), 2)
            assert all(not factor % x.denominator for x in z.values())
            w = {i: int(factor * x) for i, x in z.items()}
            for i, c in indices[j]:
                add(result[i], c, w)
            if k % 2000 == 0:
                clear()
        clear()
        return [primitive(v) for v in result]

    def add_cycles(self, cols, cycles):
        for v in self.apply(cols, cycles):
            eliminate(self.pivots, v)
        self.ranks.append(len(self.pivots))
        print("Including first-row tree cycles", len(self.pivots), flush=True)

    def last_identities(self):
        last, _ = identities_at(self.phase, self.sign, 3, 9)
        assert not last
        ids, ix = identities_at(self.phase, self.sign, 2, 10)
        words = list(ix)
        return [self.position({words[i]: x for i, x in col.items()}, 2) for col in ids]


def second(v):
    return {k: x for k, x in v.items() if k < 3 * STRIDE}
