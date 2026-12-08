"""Find integral relations among the Cartan restrictions of independent cohomology products."""
import argparse
from functools import cache
import json
from math import gcd
from pathlib import Path

from flint import fmpz_mat, fmpz_mpoly_ctx, nmod_mat

from cartan_products import cartan_weights
from compressed_images import setup
from product_quotient import recipes_at
from three_flavour_products import mask_product


def multiply(left, right):
    result = {}
    for m, a in left.items():
        for n, b in right.items():
            sign = mask_product(m, n)
            if sign:
                key = m | n
                result[key] = result.get(key, 0) + sign * a * b
    return {k: v for k, v in result.items() if v}


def coefficient_rows(group, family, recipes):
    weights = cartan_weights(group).tolist()
    rank = len(weights[0])
    ring = fmpz_mpoly_ctx.get(tuple(f"{letter}{i}" for letter in "XYZF" for i in range(rank)))
    variables = ring.gens()
    unit = {0: ring.constant(1)}
    diagonals = []
    for weight in weights:
        entries = {}
        for position, letter in enumerate((0, 1, 2, 6)):
            entries[letter] = {0: sum(x * variables[position * rank + i] for i, x in enumerate(weight))}
        for letter in (3, 4, 5):
            entries[letter] = {1 << ((letter - 3) * rank + i): ring.constant(x)
                               for i, x in enumerate(weight) if x}
        diagonals.append(entries)

    @cache
    def trace(word):
        values = {}
        for entries in diagonals:
            term = unit
            for letter in word:
                term = multiply(term, entries[letter])
            for mask, polynomial in term.items():
                values[mask] = values.get(mask, 0) + polynomial
        return values

    @cache
    def factor(i):
        values = {}
        for (paths, traces), coefficient in family[i]["expr"].items():
            if paths:
                raise ValueError("A graviton factor must be a closed trace")
            term = unit
            for word in traces:
                term = multiply(term, trace(word))
            for mask, polynomial in term.items():
                values[mask] = values.get(mask, 0) + coefficient * polynomial
        return values

    for recipe in recipes:
        term = unit
        for i in recipe:
            term = multiply(term, factor(i))
        yield {(mask, *map(int, exponents)): int(c) for mask, poly in term.items()
               for exponents, c in poly.to_dict().items()}


def pivots(matrix, prime):
    reduced, rank = nmod_mat(matrix, prime).rref()
    return [next(i for i in range(reduced.ncols()) if reduced[j, i]) for j in range(rank)]


def calculate(repository, packet, review):
    setup(repository)
    group, spin, weight = packet["group"], packet["spin"], tuple(packet["weight"])
    family, allowed = recipes_at(group, weight, spin)
    recipes = [tuple(v) for v in packet["recipes"]]
    names = [[family[i]["name"] for i in recipe] for recipe in recipes]
    if json.loads(json.dumps(names)) != packet["witnesses"] or not set(recipes) <= set(allowed):
        raise ValueError("Product names and native recipes differ")
    for key in ("group", "weight", "spin", "incoming_rank", "product_rank_lower",
                "combined_rank", "determinant", "prime"):
        if packet[key] != review[key]:
            raise ValueError(("Mismatched native quotient certificate", key))
    if len(set(recipes)) != len(recipes) or len(recipes) != review["product_rank_lower"]:
        raise ValueError("Incomplete native quotient minor")
    rows = list(coefficient_rows(group, family, recipes))
    return restriction(group, weight, spin, rows, review["prime"], review["determinant"])


def restriction(group, weight, spin, rows, native_prime, native_determinant):
    monomials = sorted(set().union(*rows))
    matrix = [[row.get(k, 0) for k in monomials] for row in rows]
    prime = 1000003
    columns = pivots([[c % prime for c in row] for row in matrix], prime)
    selected = [[row[j] for j in columns] for row in matrix]
    basis = pivots([[row[j] % prime for row in selected] for j in range(len(columns))], prime)
    minor = nmod_mat([[c % prime for c in selected[i]] for i in basis], prime)
    det = int(minor.det())
    if not det or len(columns) != len(basis):
        raise ArithmeticError("The Cartan coefficient minor is singular")
    kernel, nullity = fmpz_mat(selected).transpose().nullspace()
    full = fmpz_mat(matrix).transpose()
    relations = []
    for j in range(nullity):
        raw = [int(kernel[i, j]) for i in range(len(rows))]
        divisor = gcd(*raw)
        if next(c for c in raw if c) < 0:
            divisor = -divisor
        coeffs = [c // divisor for c in raw]
        if not (full * fmpz_mat(len(coeffs), 1, coeffs)).is_zero():
            raise ArithmeticError("The proposed relation fails on an integer polynomial coefficient")
        p = native_prime
        pivot = next(i for i, c in enumerate(coeffs) if c % p)
        relations.append(dict(terms=[[i, c] for i, c in enumerate(coeffs) if c],
                              replaced_product_row=pivot,
                              noncommuting_determinant=native_determinant * coeffs[pivot] % p))
    if len(columns) + len(relations) != len(rows):
        raise ArithmeticError("The characteristic-zero ranks do not add up")
    return dict(group=group, weight=weight, spin=spin, recipes=len(rows),
                integral_coefficient_columns=len(monomials), cartan_rank=len(columns),
                coefficient_minor=dict(prime=prime, determinant=det, rows=basis,
                                       monomials=[monomials[j] for j in columns]),
                native_prime=native_prime, relations=relations)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("repository", "products", "review", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(), json.loads(args.products.read_bytes()),
                       json.loads(args.review.read_bytes()))
    args.out.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    print(result["group"], result["weight"], result["cartan_rank"],
          result["integral_coefficient_columns"], result["relations"])
