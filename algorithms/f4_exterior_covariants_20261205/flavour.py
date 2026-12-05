"""Couple two native odd second jets by solving their literal flavour raising equations."""
from collections import Counter, defaultdict, deque
from itertools import combinations, combinations_with_replacement
from math import gcd
from pathlib import Path
import json
import sys

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "f4_third_jet_injection_20261205"))
import coupling as columns


def highest_two(shape, colour_exchange):
    pairs = list(combinations(range(4), 2))
    flavour_exchange = -colour_exchange
    wanted = defaultdict(list)
    for left, right in combinations_with_replacement(pairs, 2):
        if left == right and flavour_exchange == -1:
            continue
        weight = tuple(v - (j in left) - (j in right) for j, v in enumerate(columns.TARGET))
        wanted[weight].append((left, right))
    top = tuple(tuple(range(sum(n > i for n in shape))) for i in range(shape[0]))
    todo = deque([(tuple(shape) + (0,) * (4 - len(shape)), {top: 1})])
    rows, basis = {}, []
    while todo:
        weight, vector = todo.popleft()
        if not any(columns.dominates(weight, w) for w in wanted):
            continue
        if not columns.insert(rows.setdefault(weight, {}), vector):
            continue
        for left, right in wanted.get(weight, ()):
            val = {k + (left, right): c for k, c in vector.items()}
            if left != right:
                val.update({k + (right, left): flavour_exchange*c for k, c in vector.items()})
            basis.append(val)
        for j in range(3):
            lower = columns.act(vector, j, j+1)
            if lower:
                w = list(weight)
                w[j] -= 1
                w[j+1] += 1
                todo.append((tuple(w), lower))
    constraints = [{(i, k): v for i in range(3) for k, v in columns.act(b, i+1, i).items()}
                   for b in basis]
    keys = sorted(set().union(*constraints))
    matrix = fmpz_mat(len(keys), len(basis), [c.get(k, 0) for k in keys for c in constraints])
    kernel, dim = matrix.nullspace()
    if dim != 1:
        raise ArithmeticError(("The native exterior coupling does not have multiplicity one", shape, dim))
    terms = Counter()
    for j, b in enumerate(basis):
        for k, value in b.items():
            terms[k] += int(kernel[j, 0])*value
    terms = {k: c for k, c in terms.items() if c}
    pivot = min(k for k in terms if k[:-2] == top)
    divisor = gcd(*terms.values()) * (1 if terms[pivot] > 0 else -1)
    terms = {k: v//divisor for k, v in terms.items()}
    if any(columns.act(terms, j+1, j) for j in range(3)):
        raise ArithmeticError("Raising produced a nonzero coupled exterior polynomial")
    for k, c in terms.items():
        if terms.get(k[:-2] + (k[-1], k[-2]), 0) != flavour_exchange*c:
            raise ArithmeticError("The two full odd jet slots have the wrong exchange sign")
        if tuple(sum(i in col for col in k) for i in range(4)) != columns.TARGET:
            raise ArithmeticError("An exterior summand has the wrong native weight")
    return {"first_jet_shape": list(shape), "colour_exchange": colour_exchange,
            "leading_mark_pair": pivot[-2:], "leading_coefficient": terms[pivot],
            "terms": [[v, k[-2:], k[:-2]] for k, v in sorted(terms.items())]}


if __name__ == "__main__":
    from traces import SECTORS
    for shape, exchange in SECTORS:
        r = highest_two(tuple(map(int, shape)), exchange)
        print(json.dumps({k: v for k, v in r.items() if k != "terms"}))
