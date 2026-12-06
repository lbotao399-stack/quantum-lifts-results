"""Construct integral highest-weight proper products and certify their Cartan coefficient minor."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import gcd, isqrt, lcm
import json
from pathlib import Path

import numpy as np

from cartan_kernel import coefficient_rows
from compressed_images import setup
from modular_minors import determinant, minor
from product_quotient import expand_recipe, recipes_at
from three_flavour_products import cartan_letters, exterior_product
from two_flavours import PRIME


def modular_products(group, family, recipes, points):
    even, odd = cartan_letters(group, points, 2026120612)
    active = {i for recipe in recipes for i in recipe}
    values = {}
    for i in sorted(active):
        value = {}
        for (paths, traces), coefficient in family[i]["expr"].items():
            if paths or len(traces) != 1:
                raise ValueError("Expected a native single-trace generator")
            term = {0: np.ones_like(even[0])}
            for letter in traces[0]:
                if letter in even:
                    term = {m: v*even[letter] % PRIME for m,v in term.items()}
                else:
                    term = exterior_product(term, odd[letter])
            for mask, part in term.items():
                value[mask] = (value.get(mask, 0) + coefficient*part.sum(axis=1)) % PRIME
        values[i] = {m:v for m,v in value.items() if np.any(v)}

    @lru_cache(maxsize=2048)
    def product(word):
        if len(word) == 1:
            return values[word[0]]
        return exterior_product(product(word[:-1]), values[word[-1]])

    rows = [product(word) for word in recipes]
    masks = sorted({m for row in rows for m in row})
    matrix = np.zeros((len(rows), len(masks)*points), dtype=np.int64)
    for i, row in enumerate(rows):
        for j, mask in enumerate(masks):
            if mask in row:
                matrix[i, j*points:(j+1)*points] = row[mask]
    return matrix


def rational_lift(value):
    limit = isqrt(PRIME//2)
    a, b, s, t = PRIME, value % PRIME, 0, 1
    while b > limit:
        quotient, remainder = divmod(a, b)
        a, b, s, t = b, remainder, t, s-quotient*t
    if not 0 < abs(t) <= limit or gcd(b, t) != 1 or (b-value*t) % PRIME:
        raise ArithmeticError("The modular coefficient requires a larger reconstruction prime")
    return Fraction(b, t)


def highest_kernel(group, weight, spin):
    from hw_products import Raising
    from sp_sparse_formal_kernel_v1 import split_kernel_sparse

    family, recipes = recipes_at(group, weight, spin)
    raising = Raising(family, PRIME)
    images = [{(root, word): c for root in (1, 2)
               for word, c in raising.product(recipe, root).items()} for recipe in recipes]
    kernel, _ = split_kernel_sparse(images, PRIME)
    return family, recipes, kernel


def integral_rows(kernel, recipes, selected):
    witnesses = []
    for i in selected:
        row = kernel.getrow(i)
        coefficients = [rational_lift(int(c)) for c in row.data]
        scale = lcm(*(c.denominator for c in coefficients))
        terms = [(int(c*scale), recipes[j]) for c, j in zip(coefficients, row.indices)]
        witnesses.append(terms)
    return witnesses


def candidates(group, weight, spin, points):
    family, recipes, kernel = highest_kernel(group, weight, spin)
    ordinary = modular_products(group, family, recipes, points)
    if int(max(np.diff(kernel.indptr), default=0))*(PRIME-1)**2 >= 2**63:
        raise OverflowError("Exact modular multiplication requires a wider accumulator")
    selected, _, _ = minor(np.asarray(kernel @ ordinary) % PRIME, PRIME)
    return family, integral_rows(kernel, recipes, selected)


def certify(group, family, witnesses, weight, spin):
    from fortuity.bmn.words import charges_of_content, content
    from hw_extremal import action

    table = []
    indices = []
    basis = {}
    word_counts = []
    for terms in witnesses:
        recipes = [word for _, word in terms]
        literal = Counter()
        coeffs = Counter()
        for (c, recipe), cartan in zip(terms, coefficient_rows(group, family, recipes)):
            if not c or len(recipe) < 2:
                raise ValueError("Every summand must be a proper product with nonzero coefficient")
            for word, v in expand_recipe(family, recipe).items():
                literal[word] += c*v
            for powers, v in cartan.items():
                coeffs[powers] += c*v
        literal = {((), w):v for w,v in literal.items() if v}
        if not literal or any(charges_of_content(content(w)) != (spin, *weight) for _,w in literal):
            raise ArithmeticError("The integral product has the wrong native charge")
        if any(action(literal, i, i+1) for i in (0, 1)):
            raise ArithmeticError("The integral product fails a simple raising equation")
        expanded, = coefficient_rows(group, [{"expr": literal}], [(0,)])
        if expanded != {m:v for m,v in coeffs.items() if v}:
            raise ArithmeticError("Expanded traces and separate factors give different integral Cartan coefficients")
        word_counts.append(len(literal))
        table.append(coeffs)
        residual = {m:v % PRIME for m,v in coeffs.items() if v % PRIME}
        while residual:
            m = min(residual)
            c = residual[m]
            if m not in basis:
                inverse = pow(c, -1, PRIME)
                basis[m] = {n:v*inverse % PRIME for n,v in residual.items()}
                indices.append(m)
                break
            for n,v in basis[m].items():
                u = (residual.get(n, 0)-c*v) % PRIME
                if u:
                    residual[n] = u
                else:
                    residual.pop(n, None)
        else:
            raise ArithmeticError("The integral Cartan product rows are dependent")
    square = np.array([[row[m] % PRIME for m in indices] for row in table],
                      dtype=np.int64).reshape(len(table),len(table))
    det = determinant(square, PRIME)
    if not det:
        raise ArithmeticError("The integral Cartan coefficient minor is singular")
    return dict(group=group, weight=weight, spin=spin, prime=PRIME, rank=len(witnesses),
                determinant=det, monomials=indices, literal_trace_words=word_counts, witnesses=witnesses)


def run(repository, group, weight, spin, points):
    setup(repository)
    family, witnesses = candidates(group, weight, spin, points)
    return certify(group, family, witnesses, weight, spin)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--group", choices=("G2", "Sp3"), required=True)
    p.add_argument("--weight", nargs=3, type=int, required=True)
    p.add_argument("--spin", type=int, required=True)
    p.add_argument("--points", type=int, default=16)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    result = run(a.repository.resolve(), a.group, tuple(a.weight), a.spin, a.points)
    a.out.write_text(json.dumps(result, separators=(",", ":"))+"\n")
    print(result["group"], result["weight"], result["spin"], result["rank"], result["determinant"])
