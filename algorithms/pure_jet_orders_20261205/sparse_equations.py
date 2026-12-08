"""Rational sparse elimination, a full free-coordinate chart, and direct original-row verification."""
from heapq import heapify, heappop, heappush

from flint import fmpq


def accumulate(row, key, value):
    if value:
        value += row.get(key, 0)
        if value:
            row[key] = value
        else:
            del row[key]


def eliminate(original, width, chart=True):
    """Eliminate homogeneous rows. Return the ordered minor and, if requested, its full nullspace."""
    rows = [dict(r) for r in original]
    incident = [set() for _ in range(width)]
    for i, row in enumerate(rows):
        for j in row:
            incident[j].add(i)
    queue = [(len(row), i) for i, row in enumerate(rows) if row]
    heapify(queue)
    triangular, selected = [], []
    while queue:
        size, i = heappop(queue)
        row = rows[i]
        if size != len(row):
            continue
        j = min(row, key=lambda k: (len(incident[k]), k))
        value = row[j]
        for k in row:
            incident[k].remove(i)
        del row[j]
        tail = {k: fmpq(c)/value for k, c in row.items()}
        selected.append((i, j, value))
        if chart:
            triangular.append((j, tail))
        rows[i] = {}
        for t in list(incident[j]):
            target = rows[t]
            multiplier = target.pop(j)
            for k, c in tail.items():
                before = k in target
                accumulate(target, k, -multiplier*c)
                if before != (k in target):
                    if before:
                        incident[k].remove(t)
                    else:
                        incident[k].add(t)
            if target:
                heappush(queue, (len(target), t))
        incident[j].clear()
    if not chart:
        return selected, None, None
    solved = {j for _, j, _ in selected}
    free = [j for j in range(width) if j not in solved]
    vectors = [{} for _ in range(width)]
    for k, j in enumerate(free):
        vectors[j] = {k: fmpq(1)}
    for j, tail in reversed(triangular):
        for k, c in tail.items():
            for t, d in vectors[k].items():
                accumulate(vectors[j], t, -c*d)
    for row in original:
        result = {}
        for j, c in row.items():
            for k, d in vectors[j].items():
                accumulate(result, k, c*d)
        if result:
            raise ArithmeticError("A homogeneous column fails an original equation")
    return selected, free, vectors
