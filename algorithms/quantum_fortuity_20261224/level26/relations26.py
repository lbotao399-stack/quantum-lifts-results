"""Remove the splits of input relations and test every alternative leading term."""

from random import Random

from couplings import add
from exact26 import combination, kernel
from leigh import split
from spaces26 import MIXED, identities_at
from traces18 import eliminate, primitive
from words22 import clear, project_column


def probes(ids, names):
    """Word coefficients separating all identities (exact rank over the rationals)."""
    rows = [{} for _ in names]
    for j, col in enumerate(ids):
        for i, x in col.items():
            rows[i][j] = x
    keys = list(names)
    assert all(names[k] == i for i, k in enumerate(keys))
    Random(1).shuffle(keys)
    pivots = {}
    selected, columns = {}, [{} for _ in ids]
    for w in keys:
        a = rows[names[w]]
        if eliminate(pivots, a) is None:
            i = len(selected)
            selected[w] = i
            for j, x in a.items():
                columns[j][i] = x
            if len(selected) == len(ids):
                break
    assert len(selected) == len(ids)
    return selected, columns


def splits(ids, names, p, sign, selected=None):
    """Apply eight times the tree split. With selected=None retain all coordinates."""
    output = {}
    images = {}
    for w, i in names.items():
        if i % 5000 == 0:
            clear()
        a = project_column(split(w, 8, None, 1), p, sign)
        v = {}
        for k, x in a.items():
            if selected is not None and k not in selected:
                continue
            j = output.setdefault(k, len(output)) if selected is None else selected[k]
            assert 8 % x.denominator == 0
            v[j] = int(8 * x)
        if v:
            images[i] = v
    clear()
    for u in ids:
        a = {}
        for i, x in u.items():
            if i in images:
                add(a, x, images[i])
        yield a


def remaining(phase, sign, p):
    """Complement to D0 of identities inside all identities one letter longer.

    The differential descends. Hence measuring D0 I on separating coordinates
    retains its exact rank in the full space of identities.
    """
    ids, names = identities_at(phase, sign, p, 11)
    selected, columns = probes(ids, names)
    src, words = identities_at(phase, sign, p, 10)
    pivots = {}
    for z in splits(src, words, p, sign, selected):
        eliminate(pivots, z)
    r = len(pivots)
    use = []
    for i in sorted(range(len(ids)), key=lambda j: len(ids[j])):
        if eliminate(pivots, columns[i]) is None:
            use.append(ids[i])
    assert r + len(use) == len(ids) == len(pivots)
    print(
        "Identities at row",
        p,
        "length 10,11,split rank,remaining",
        len(src),
        len(ids),
        r,
        len(use),
        flush=True,
    )
    return use, names, (len(src), len(ids), r, len(use))


def leading(phase, sign, products):
    """Tree-closed combinations of all input identities and possible lower products."""
    ids, names, data = remaining(phase, sign, 0)
    m = len(ids)
    for col in products:
        ids.append({names.setdefault(w, len(names)): x for w, x in col.items()})
    cols = list(splits(ids, names, 0, sign))
    ys = kernel(cols)
    # Reduced echelon always chooses pivot columns from the left.
    assert all(any(j >= m for j in y) for y in ys)
    print(
        "Tree split rank on remaining identities",
        m,
        "with products",
        len(ids) - len(ys),
        "dependencies",
        len(ys),
        flush=True,
    )
    if phase == MIXED:
        assert data == (102, 525, 99, 426)
        assert len(products) == 8 and len(ys) == 2
    else:
        assert data == ((110, 501, 105, 396) if sign == 1 else (103, 477, 96, 381))
        assert not products and not ys
    words = list(names)
    return [
        {words[i]: x for i, x in primitive(combination(ids, y)).items()} for y in ys
    ]
