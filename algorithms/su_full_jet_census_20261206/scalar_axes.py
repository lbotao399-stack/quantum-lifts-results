"""Reduce the full one-flavour, zero- and one-dotted-jet trace spaces over Q."""
import argparse
from collections import Counter
from functools import cache
from math import prod
import json
from pathlib import Path

from flint import fmpq_mpoly_ctx

from frontier import CUTOFFS


@cache
def partitions(degree, maximum):
    if degree == 0:
        return ((),)
    return tuple((part, *tail) for part in range(2, min(degree, maximum) + 1)
                 for tail in partitions(degree - part, part))


def recipes(degree, kind, maximum):
    if kind == "scalar":
        return [(0, p) for p in partitions(degree, maximum)]
    unmarked = degree - int(kind == "dotted_scalar")
    return [(k, p) for k in range(1, min(unmarked, maximum - 1) + 1)
            for p in partitions(unmarked - k, maximum)]


def trace_polynomials(colours, degree):
    names = [f"p{i}" for i in range(2, colours + 1)] + [f"b{i}" for i in range(1, colours)]
    ctx = fmpq_mpoly_ctx.get(tuple(names))
    variables = ctx.gens()
    scalar = [ctx.constant(colours), ctx.constant(0), *variables[:colours - 1]]
    marked = [ctx.constant(0), *variables[colours - 1:]]
    elementary = [ctx.constant(1)]
    for k in range(1, colours + 1):
        elementary.append(sum((-1)**(j - 1) * elementary[k - j] * scalar[j]
                              for j in range(1, k + 1)) / k)
    for traces in (scalar, marked):
        for k in range(len(traces), degree + 1):
            traces.append(sum((-1)**(j - 1) * elementary[j] * traces[k - j]
                              for j in range(1, colours + 1)))
    return ctx.constant(1), scalar, marked


def block(colours, degree, kind, polynomials):
    length = degree + int(kind == "gaugino")
    formal = recipes(degree, kind, max(length, 1))
    basis = recipes(degree, kind, colours)
    one, scalar, marked = polynomials
    indices = {}
    for i, (k, parts) in enumerate(basis):
        counts = Counter(parts)
        powers = tuple(counts[j] for j in range(2, colours + 1)) + tuple(int(k == j) for j in range(1, colours))
        indices[powers] = i
    reductions = []
    for k, parts in formal:
        polynomial = prod((scalar[j] for j in parts), start=marked[k] if k else one)
        reductions.append(sorted([indices[powers], int(c.p), int(c.q)] for powers, c in polynomial.to_dict().items()))
    if len(indices) != len(basis):
        raise ArithmeticError("Repeated finite trace monomial")
    where = {recipe: i for i, recipe in enumerate(basis)}
    products = [i for i, (k, parts) in enumerate(basis) if len(parts) + bool(k) >= 2]
    descendants = []
    if kind == "dotted_scalar" and degree:
        for _, parts in recipes(degree, "scalar", colours):
            row = []
            for part, multiplicity in Counter(parts).items():
                remaining = list(parts)
                remaining.remove(part)
                row.append([where[part - 1, tuple(remaining)], part * multiplicity])
            descendants.append(sorted(row))
    unit = int(kind == "scalar" and degree == 0)
    product_set = set(products)
    intersection = sum(all(i in product_set for i, _ in row) for row in descendants)
    return dict(kind=kind, theta_degree=degree, length=length, conjugation=(-1)**length,
                stable_basis=formal, finite_basis=basis, stable_to_finite=reductions,
                relation_dimension=len(formal) - len(basis), cohomology=len(basis), unit=unit,
                proper_product_basis=products, translation_rows=descendants,
                product_translation_intersection=intersection,
                quotient_by_products_and_translations=len(basis) - unit - len(products) - len(descendants) + intersection,
                fortuitous_quotient=0)


def calculate():
    groups = []
    for n, cutoff in CUTOFFS.items():
        polynomials = trace_polynomials(n, cutoff // 2)
        rows = []
        for kind in ("scalar", "dotted_scalar", "gaugino"):
            dotted = int(kind != "scalar")
            for degree in range((cutoff - 3 * dotted) // 2 + 1):
                rows.append(block(n, degree, kind, polynomials))
        groups.append(dict(colours=n, cutoff=cutoff, rows=rows))
    return groups


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = p.parse_args()
    encoded = (json.dumps(calculate(), separators=(",", ":")) + "\n").encode()
    if args.out:
        args.out.write_bytes(encoded)
    elif encoded != args.verify.read_bytes():
        raise ArithmeticError("The one-flavour rational trace reductions differ")
