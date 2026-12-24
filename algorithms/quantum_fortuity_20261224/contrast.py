"""A mixed spectator lifts where its two diagonal counterparts survive."""

from couplings import add, P
from cayley import collect
from birth22 import normal_forms
from leigh import multiply, split, deg
from third22 import apply
from traces18 import eliminate, integral, modulo
from triangle import one
from words22 import clear, count, groups, project_column, relations

PHASE = (0, 1, 1)


def test():
    source = collect([(1, "XX XXAXA YZ")])
    target = multiply(P, collect([(1, "XX YZ")]))
    assert not apply(source, n=6) and not apply(target, n=6)
    assert not apply(target, one, n=6)
    index = {1: {}, 2: {}}

    def pos(v, p):
        d = index[p]
        r = {d.setdefault(w, len(d) + p * 50000): c for w, c in v.items()}
        assert len(d) < 50000
        return r

    def column(v, p):
        return pos(project_column(v, p), p)

    # Work in the original trace coordinates. Only the middle and last rows
    # of the second-order equation are needed here.
    pivots = {}
    dims = []
    for p in (2, 1):
        cols = []
        for group in groups(p, 9 - p, phase=PHASE):
            for v in group:
                sizes = sorted((deg[i] for t in v for i, g, h in t), reverse=True)
                assert sum(sizes[:3]) < 6
                z = column(split(v, 6, None, 1), p)
                k = len(z)
                if p == 1:
                    z.update(column(one(v, 6, None, 1), 2))
                cols.append((k, len(z), integral(z)))
            clear()
        assert len(cols) == count(9 - p, p, 10, phase=PHASE)
        for _, _, z in sorted(cols, key=lambda t: t[:2]):
            eliminate(pivots, z)
        dims.append(len(cols))
    assert len(pivots) == 12061
    z = column(target, 2)
    v = column(apply(source, one, n=6), 1)
    assert not modulo(pivots, [integral(add(v, -8, z))])
    basis = normal_forms(pivots)

    def reduce(z):
        v = {}
        for k, x in z.items():
            add(v, x, basis.get(k, {k: 1}))
        return integral(v)

    finite = {}
    sizes = []
    for p in (2, 1):
        length = 10 - p
        diff = count(length, p, 10, phase=PHASE) - count(length, p, 6, phase=PHASE)
        ids = {}
        for y in relations(p, length, 6, phase=PHASE):
            col = integral(pos(y, p))
            if eliminate(ids, col) is None:
                eliminate(finite, reduce(col))
            if len(ids) == diff:
                break
        assert len(ids) == diff
        sizes.append((diff, len(finite)))
        clear()
    assert sizes == [(19, 17), (402, 228)]
    assert modulo(finite, [reduce(z)])
    print(
        "Mixed spectator, corrections",
        dims,
        "rank",
        len(pivots),
        "identities",
        sizes,
        "second coefficient",
        8,
    )


if __name__ == "__main__":
    test()
