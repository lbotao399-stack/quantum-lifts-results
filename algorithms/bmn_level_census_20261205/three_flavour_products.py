"""Evaluate universal closed proper products on the symplectic or exceptional Cartan."""
from functools import lru_cache

import numpy as np

from cartan_products import cartan_weights
from modular_minors import minor
from two_flavours import PRIME


def ordinary_dimensions(characters, weight):
    """Restrict each GL(3) character along GL(3) > GL(2) > GL(1)."""
    x, y, z = weight
    if sum(weight) * 2 != characters["level"] or min(weight) < 0:
        raise ValueError("The ordinary weight must lie at the supplied level")
    blocks = [dict() for _ in characters["columns"][0]["blocks"]]
    for column in characters["columns"]:
        a, b, c = column["weight"]
        multiplicity = sum(c <= x+y-p <= b and p >= x >= x+y-p for p in range(b, a+1))
        if not multiplicity:
            continue
        for spin, row in enumerate(column["blocks"]):
            for raw, count in row["by_fermions"].items():
                degree = int(raw)
                blocks[spin][degree] = blocks[spin].get(degree, 0) + multiplicity * count
    while blocks and not blocks[-1]:
        blocks.pop()
    return blocks


def mask_product(left, right):
    if left & right:
        return 0
    sign = 1
    while left:
        bit = left & -left
        if (right & (bit-1)).bit_count() % 2:
            sign = -sign
        left -= bit
    return sign


def exterior_product(left, right):
    result = {}
    for m, a in left.items():
        for n, b in right.items():
            sign = mask_product(m, n)
            if sign:
                key = m | n
                result[key] = (result.get(key, 0) + sign*a*b) % PRIME
    return result


def cartan_letters(group, points, seed):
    weights = cartan_weights(group)
    rank = weights.shape[1]
    rng = np.random.Generator(np.random.PCG64(seed))
    even = {letter: (rng.integers(PRIME, size=(points, rank)) @ weights.T) % PRIME
            for letter in (0, 1, 2, 6)}
    odd = {letter: {1 << ((letter-3)*rank+i): weights[:, i] for i in range(rank)}
           for letter in (3, 4, 5)}
    return even, odd


def proper_products(group, weight, spin, points, seed):
    from fortuity.bmn.words import Q_expr, expr_sector, graviton_generators
    from protected import monomials

    sector = (spin, *weight)
    even, odd = cartan_letters(group, points, seed)
    generators, values = [], []
    for name, expr in graviton_generators(6, 1, qmax=sector):
        if name[1] % 2 or not expr:
            continue
        if Q_expr(expr):
            raise ArithmeticError("A graviton factor is not universally closed")
        value = {}
        for multi, coefficient in expr.items():
            trace, = multi
            term = {0: np.ones_like(even[0])}
            for letter in trace:
                if letter in even:
                    term = {mask: v * even[letter] % PRIME for mask, v in term.items()}
                else:
                    term = exterior_product(term, odd[letter])
            for mask, v in term.items():
                value[mask] = (value.get(mask, 0) + (coefficient % PRIME)*v.sum(axis=1)) % PRIME
        value = {mask: v for mask, v in value.items() if np.any(v)}
        if value:
            generators.append(dict(name=name, sector=expr_sector(expr), odd=int(name[0]=="v"), reflection=0))
            values.append(value)

    recipes = [word for word in monomials(generators, sector, 0) if len(word) >= 2]
    mask_set = set()
    rows = []
    @lru_cache(maxsize=2048)
    def evaluate(word):
        if len(word) == 1:
            return values[word[0]]
        return exterior_product(evaluate(word[:-1]), values[word[-1]])
    for word in recipes:
        row = evaluate(word)
        mask_set.update(row)
        rows.append(row)
    masks = sorted(mask_set)
    matrix = np.zeros((len(rows), len(masks)*points), dtype=np.int64)
    for i, row in enumerate(rows):
        for j, mask in enumerate(masks):
            if mask in row:
                matrix[i, j*points:(j+1)*points] = row[mask]
    selected, columns, det = minor(matrix, PRIME)
    return dict(spin=spin, points=points, seed=seed, masks=masks, candidates=len(recipes),
                witnesses=[[generators[i]["name"] for i in recipes[j]] for j in selected],
                evaluation_columns=columns, determinant=det)
