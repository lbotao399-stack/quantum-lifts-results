"""Check the native trace differential, finite identities and descendant intersections."""
import argparse
from collections import Counter
import csv
import gzip
from itertools import combinations_with_replacement
import json
from math import prod
from pathlib import Path
import sys

from flint import fmpq, fmpq_mat, fmpq_mpoly_ctx, nmod_mat


def all_traces(degree, kind, maximum):
    # Enumerate the number of unmarked traces first. Their lengths are unordered.
    if kind == "scalar":
        powers = (0,)
    else:
        powers = range(1, min(maximum - 1, degree - int(kind == "dotted_scalar")) + 1)
    traces = set()
    for k in powers:
        remaining = degree - k - int(kind == "dotted_scalar")
        for count in range(remaining // 2 + 1):
            for parts in combinations_with_replacement(range(2, min(maximum, remaining) + 1), count):
                if sum(parts) == remaining:
                    traces.add((k, tuple(reversed(parts))))
    return traces


def trace_word(recipe, kind, flavour, direction):
    k, parts = recipe
    scalar = (0, 0, (flavour,))
    traces = [(scalar,) * p for p in parts]
    if k:
        marked = (*direction, (flavour,) if kind == "dotted_scalar" else ())
        traces.append((scalar,) * k + (marked,))
    return tuple(traces)


def diagonals(n, cap):
    ctx = fmpq_mpoly_ctx.get(tuple(f"{kind}{i}" for kind in ("x", "b") for i in range(n - 1)))
    xs = list(ctx.gens()[:n - 1])
    bs = list(ctx.gens()[n - 1:])
    xs.append(-sum(xs))
    bs.append(-sum(bs))
    scalar = [sum(x**k for x in xs) for k in range(cap + 1)]
    marked = [sum(b*x**k for x, b in zip(xs, bs, strict=True)) for k in range(cap + 1)]
    return ctx, scalar, marked


def minor(polynomials):
    prime = 1000003
    entries = [p.to_dict() for p in polynomials]
    columns = sorted(set().union(*(e.keys() for e in entries)))
    values = [[int(e.get(m, 0)) for m in columns] for e in entries]
    if not values:
        return dict(columns=[], determinant=1)
    reduced, rank = nmod_mat(values, prime).rref()
    if rank != len(values):
        raise ArithmeticError("Dependent proposed finite trace basis")
    pivots = [next(j for j in range(len(columns)) if reduced[i, j]) for i in range(rank)]
    det = int(nmod_mat([[row[j] for j in pivots] for row in values], prime).det())
    if not det:
        raise ArithmeticError("Zero Cartan coefficient determinant")
    return dict(columns=[list(map(int, columns[j])) for j in pivots], determinant=det)


def check_block(row, n, diagonal, native):
    kind, degree, length = row["kind"], row["theta_degree"], row["length"]
    ctx, scalar, marked = diagonal
    formal, basis = [[(k, tuple(p)) for k, p in row[key]] for key in ("stable_basis", "finite_basis")]
    for recipes, bound in ((formal, max(length, 1)), (basis, n)):
        if len(set(recipes)) != len(recipes) or set(recipes) != all_traces(degree, kind, bound):
            raise ArithmeticError("The complete multitrace inventory differs")
    if length != degree + int(kind == "gaugino") or row["conjugation"] != (-1)**length:
        raise ArithmeticError("Wrong native length or parity")

    def value(recipe):
        k, parts = recipe
        return prod((scalar[s] for s in parts), start=marked[k] if k else ctx.constant(1))

    values = [value(recipe) for recipe in basis]
    certificate = minor(values)
    checks = 0
    for recipe, coordinate in zip(formal, row["stable_to_finite"], strict=True):
        coefficients = dict((i, fmpq(p, q)) for i, p, q in coordinate)
        if (len(coefficients) != len(coordinate) or any(i not in range(len(basis)) for i in coefficients)
                or sum((c * values[i] for i, c in coefficients.items()), ctx.constant(0)) != value(recipe)):
            raise ArithmeticError("A rational trace identity fails on the full symbolic Cartan")
        directions = ((1, 0), (0, 1)) if kind != "scalar" else ((0, 0),)
        for flavour in range(3):
            for direction in directions:
                word = trace_word(recipe, kind, flavour, direction)
                expr = native.canonical({word: 1})
                if (not expr or native.differential(expr)
                        or native.conjugate(expr) != {w: (-1)**length * c for w, c in expr.items()}):
                    raise ArithmeticError("The native closure or conjugation equation fails")
                checks += 1
    products = [i for i, (k, parts) in enumerate(basis) if len(parts) + bool(k) > 1]
    if products != row["proper_product_basis"]:
        raise ArithmeticError("The proper-product basis differs")
    derivatives = row["translation_rows"]
    source = all_traces(degree, "scalar", n) if kind == "dotted_scalar" and degree else set()
    # The order of source power-sum monomials is immaterial for the image. Compare
    # all derivative polynomials, including the traceless last matrix entry.
    variables = ctx.gens()
    native_derivatives = {str(sum((variables[n-1+i] * value(recipe).derivative(i)
                                  for i in range(n-1)), ctx.constant(0))) for recipe in source}
    derived = []
    for terms in derivatives:
        vector = [0] * len(basis)
        for i, coeff in terms:
            if not 0 <= i < len(basis) or vector[i] or not coeff:
                raise ValueError("Invalid derivative coefficient")
            vector[i] = coeff
        derived.append(vector)
    if ({str(sum((c*v for c, v in zip(vector, values, strict=True)), ctx.constant(0))) for vector in derived}
            != native_derivatives or len(derived) != len(source)):
        raise ArithmeticError("The native total derivatives differ")
    products_matrix = [[int(i == j) for j in range(len(basis))] for i in products]
    def rank(rows):
        return fmpq_mat(rows).rank() if rows else 0
    joint = rank(derived + products_matrix)
    unit = int(kind == "scalar" and degree == 0)
    if (row["cohomology"] != len(basis) or row["unit"] != unit or row["relation_dimension"] != len(formal)-len(basis)
            or row["fortuitous_quotient"] or rank(derived) != len(source)
            or row["product_translation_intersection"] != len(derived)+len(products)-joint
            or row["quotient_by_products_and_translations"] != len(basis)-joint-unit):
        raise ArithmeticError("The finite quotient or descendant ranks differ")
    return dict(kind=kind, theta_degree=degree, native_closure_and_parity_checks=checks,
                prime=1000003, **certificate)


def review(repository, directory):
    runtime = repository / "algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync"
    sys.path.insert(0, str(runtime))
    import su_trace_adapter_v1 as native
    from fortuity.full.letters import letters_up_to

    results = []
    for group in json.loads((directory / "scalar-axes.json").read_bytes()):
        n, cutoff = group["colours"], group["cutoff"]
        if (n, cutoff) not in ((3, 30), (4, 28)):
            raise ValueError("Unexpected census frontier")
        rows = {(r["kind"], r["theta_degree"]): r for r in group["rows"]}
        expected = {(kind, d) for kind, dots in (("scalar", 0), ("dotted_scalar", 1), ("gaugino", 1))
                    for d in range((cutoff - 3*dots)//2 + 1)}
        if set(rows) != expected or len(rows) != len(group["rows"]):
            raise ValueError("Incomplete one-flavour and one-jet certificate")
        diagonal = diagonals(n, cutoff // 2)
        minors = [check_block(r, n, diagonal, native) for r in group["rows"]]
        totals = Counter()
        with gzip.open(directory / f"su{n}-blocks.csv.gz", "rt") as handle:
            for entry in csv.reader(handle):
                if entry[0] == "N":
                    continue
                colours, level, plus, minus, *theta, length, parity = map(int, entry)
                if plus + minus > 1 or sum(v > 0 for v in theta) > 1:
                    continue
                degree = sum(theta)
                if colours != n or level != 3*(plus+minus)+2*degree:
                    raise ArithmeticError("The row lies outside the registered native level")
                totals["resolved_blocks"] += 1
                kinds = ("dotted_scalar", "gaugino") if plus + minus else ("scalar",)
                for kind in kinds:
                    row = rows[kind, degree]
                    if (row["length"], row["conjugation"]) != (length, parity) or not row["cohomology"]:
                        continue
                    totals["nonempty_blocks"] += 1
                    totals["cohomology"] += row["cohomology"]
                    totals["proper_products"] += len(row["proper_product_basis"])
                    totals["translations"] += len(row["translation_rows"])
                    totals["intersection"] += row["product_translation_intersection"]
                    totals["quotient"] += row["quotient_by_products_and_translations"]
                    totals["unit"] += row["unit"]
        for direction in ((0, 0), (1, 0), (0, 1)):
            for flavour in range(3):
                alphabet = {l for l in letters_up_to(*direction) if set(l[2]) <= {flavour}}
                expected = {(0, 0, (flavour,))}
                if any(direction):
                    expected.update({(*direction, ()), (*direction, (flavour,))})
                if alphabet != expected:
                    raise ArithmeticError("A native Taylor letter is unaccounted for")
        if totals["cohomology"] != totals["proper_products"] + totals["translations"] - totals["intersection"] + totals["quotient"] + totals["unit"]:
            raise ArithmeticError("The certified subspaces fail inclusion-exclusion")
        results.append(dict(colours=n, totals=dict(totals), minors=minors))
    if [r["colours"] for r in results] != [3, 4]:
        raise ValueError("Both registered groups are required")
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    a = p.parse_args()
    result = review(a.repository.resolve(), a.data)
    raw = (json.dumps(result, separators=(",", ":")) + "\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes() != raw:
        raise ArithmeticError("The native and Cartan review differs")
    for group in result:
        print(group["colours"], group["totals"])
