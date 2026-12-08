"""Solve the native flavour raising equations on literal alternating columns."""
from collections import Counter, deque
from fractions import Fraction
from itertools import combinations
from math import gcd

from flint import fmpz_mat

TARGET = (4, 4, 4, 2)


def act(terms, before, after):
    result = Counter()
    for columns, coefficient in terms.items():
        for j, col in enumerate(columns):
            if before not in col or after in col:
                continue
            changed = tuple(after if i == before else i for i in col)
            inversions = sum(a > b for k, a in enumerate(changed) for b in changed[k+1:])
            key = columns[:j] + (tuple(sorted(changed)),) + columns[j+1:]
            result[key] += coefficient * (-1)**inversions
    return {k: v for k, v in result.items() if v}


def insert(rows, vector):
    reduced = {k: Fraction(c) for k, c in vector.items()}
    for pivot, row in rows.items():
        c = reduced.get(pivot, 0)
        if c:
            for k, v in row.items():
                reduced[k] = reduced.get(k, 0) - c * v
            reduced = {k: v for k, v in reduced.items() if v}
    if not reduced:
        return False
    pivot = min(reduced)
    rows[pivot] = {k: v / reduced[pivot] for k, v in reduced.items()}
    return True


def dominates(left, right):
    return all(sum(left[:i]) >= sum(right[:i]) for i in (1, 2, 3))


def highest(shape, order):
    heights = [sum(n > i for n in shape) for i in range(shape[0])]
    top = tuple(tuple(range(h)) for h in heights)
    targets = {tuple(v - int(j in mark) for j, v in enumerate(TARGET)): mark
               for mark in combinations(range(4), order)}
    rows, candidates = {}, []
    todo = deque([(tuple(shape), {top: 1})])
    while todo:
        weight, vector = todo.popleft()
        if not any(dominates(weight, w) for w in targets):
            continue
        if not insert(rows.setdefault(weight, {}), vector):
            continue
        if weight in targets:
            candidates.append({cols + (targets[weight],): c for cols, c in vector.items()})
        for i in range(3):
            lower = act(vector, i, i + 1)
            if lower:
                w = list(weight)
                w[i] -= 1
                w[i+1] += 1
                todo.append((tuple(w), lower))
    constraints = [{(i, k): v for i in range(3) for k, v in act(c, i+1, i).items()}
                   for c in candidates]
    keys = sorted(set().union(*constraints))
    matrix = fmpz_mat(len(keys), len(candidates), [c.get(k, 0) for k in keys for c in constraints])
    kernel, dim = matrix.nullspace()
    if dim != 1:
        raise ArithmeticError(("Nonunique native highest coupling", shape, dim))
    combined = Counter()
    for j, c in enumerate(candidates):
        for k, v in c.items():
            combined[k] += int(kernel[j, 0]) * v
    combined = {k: c for k, c in combined.items() if c}
    leading = top + (targets[tuple(shape)],)
    divisor = gcd(*combined.values()) * (1 if combined[leading] > 0 else -1)
    combined = {k: c // divisor for k, c in combined.items()}
    if any(act(combined, i+1, i) for i in range(3)):
        raise ArithmeticError("A native flavour raising residual is nonzero")
    for columns in combined:
        if tuple(sum(i in col for col in columns) for i in range(4)) != TARGET:
            raise ArithmeticError("Wrong original flavour weight")
    return {"shape": list(shape), "jet_order": order, "leading_mark": list(leading[-1]),
            "leading_coefficient": combined[leading],
            "terms": [[c, list(k[-1]), [list(col) for col in k[:-1]]] for k, c in sorted(combined.items())]}


if __name__ == "__main__":
    import json
    for shape, order in (((4, 3, 3, 1), 3), ((3, 3, 3, 2), 3),
                         ((4, 4, 3, 1), 2), ((4, 3, 3, 2), 2)):
        print(json.dumps(highest(shape, order)))
