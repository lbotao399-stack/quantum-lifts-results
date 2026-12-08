"""Ranks of all polarized scalar multiplications on the spin-five symplectic Cartan image."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
import json
from pathlib import Path
from zipfile import ZipFile

from flint import fmpz_mat, nmod_mat

from compressed_images import setup
from flavour_spectrum import flavour_weights
from product_quotient import recipes_at
from review_symplectic_product_character import diagonal_factors, multiply
from review_three import weight_multiplicity


def independent_columns(matrix):
    reduced, rank = matrix.rref()
    col = 0
    selected = []
    for row in range(rank):
        while not reduced[row, col]:
            col += 1
        selected.append(col)
        col += 1
    return selected


def coefficient_minor(selected, values, columns, prime):
    coefficients = nmod_mat(len(selected), len(columns), prime)
    where = {m: j for j, m in enumerate(columns)}
    for i, source in enumerate(selected):
        for m, c in values[source].items():
            if m in where:
                coefficients[i, where[m]] = c % prime
    pivot_rows = independent_columns(coefficients.transpose())
    rank = len(pivot_rows)
    rectangle = nmod_mat(rank, len(columns), [
        int(coefficients[i, j]) for i in pivot_rows for j in range(len(columns))], prime)
    pivots = independent_columns(rectangle)
    square = nmod_mat(rank, rank, [int(rectangle[i, j]) for i in range(rank) for j in pivots], prime)
    det = int(square.det())
    if not det:
        raise ArithmeticError("The scalar product coefficient minor vanishes")
    return dict(rank=rank, rows=[selected[i] for i in pivot_rows], columns=[columns[i] for i in pivots], determinant=det)


def image(block, selected, values):
    excluded = sorted(set(range(block["recipes"])).difference(selected))
    location = {n: k for k, n in enumerate(excluded)}
    projected = fmpz_mat(len(block["relations"]), len(excluded))
    for i, (_, terms) in enumerate(block["relations"]):
        for n, c in terms:
            if n in location:
                projected[i, location[n]] = c
    projected_rank = projected.rank()
    quotient = len(excluded) - projected_rank
    proof = coefficient_minor(selected, values, block["columns"], block["prime"])
    if proof["rank"] + quotient != block["rank"]:
        raise ArithmeticError("The diagonal traces and rational relation quotient disagree")
    return dict(**proof, quotient=quotient, recipes=len(selected), projected_relation_rank=projected_rank)


def ordinary_source(spectrum):
    result = Counter()
    for row in spectrum["columns"]:
        n = row["cohomology"][5]
        if n:
            result.update({weight: m*n for weight, m in flavour_weights(tuple(row["weight"])).items()})
    if sum(result.values()) != spectrum["spin_dimensions"][5]:
        raise ArithmeticError("The level and its ordinary flavour spectrum disagree")
    return result


def tensor_dimension(weight, factor_weights, source):
    return sum(source[tuple(w-q for w,q in zip(weight, factor, strict=True))] for factor in factor_weights)


def calculate(repository, data):
    setup(repository)
    target = json.loads((data / "product-character-Sp3-5.json").read_bytes())
    if (target["group"], target["level"], target["spin"]) != ("Sp3", 30, 5):
        raise ValueError("Unexpected Cartan product character")
    family, _ = recipes_at("Sp3", (2, 0, 0), 0)
    factors = diagonal_factors(family)
    scalar_degrees = {i: g["name"][1] for i, g in enumerate(family) if g["name"][0] == "u"}
    if Counter(scalar_degrees.values()) != {2: 6, 4: 15, 6: 28}:
        raise ArithmeticError("Incomplete scalar polarizations")
    sources = {}
    source_weights = {}
    spectra = {}
    for degree in (2, 4, 6):
        level = 30-2*degree
        with ZipFile(data / f"sp3-level{level}-native.zip") as archive:
            row = json.loads(archive.read("spectrum.json"))
        if row["group"] != "Sp3" or row["level"] != level:
            raise ValueError("Unexpected scalar multiplication source")
        sources[degree] = row["spin_dimensions"][5]
        source_weights[degree] = ordinary_source(row)
        spectra[level] = row

    @lru_cache(maxsize=512)
    def expand(recipe):
        if not recipe:
            return {0: 1}
        return multiply(expand(recipe[:-1]), factors[recipe[-1]])

    quadratics = [tuple(g["sector"][1:]) for i, g in enumerate(family) if scalar_degrees.get(i) == 2]
    quartics = [tuple(g["sector"][1:]) for i, g in enumerate(family) if scalar_degrees.get(i) == 4]
    exterior_weights = [tuple(x+y for x,y in zip(q, r, strict=True)) for q, r in combinations(quadratics, 2)]
    first_map = []
    first_rank = 0
    for column in spectra[26]["columns"]:
        weight = tuple(column["weight"])
        _, recipes = recipes_at("Sp3", weight, 5)
        selected = [i for i, r in enumerate(recipes) if any(scalar_degrees.get(j) == 2 for j in r)]
        values = {i: expand(tuple(recipes[i])) for i in selected}
        columns = sorted(set().union(*(row.keys() for row in values.values())))
        minor = coefficient_minor(selected, values, columns, 1000003)
        if minor["rank"] != tensor_dimension(weight, quadratics, source_weights[4]):
            raise ArithmeticError("Quadratic multiplication from level 22 has a kernel")
        first_map.append(dict(weight=weight, **minor))
        first_rank += len(set(permutations(weight))) * minor["rank"]
    if first_rank != len(quadratics)*sources[4]:
        raise ArithmeticError("Incomplete level-22 multiplication domain")

    blocks = []
    totals = Counter()
    highest = {}
    for b in target["blocks"]:
        w = tuple(b["weight"])
        _, recipes = recipes_at("Sp3", w, 5)
        if len(recipes) != b["recipes"] or len(b["relations"])+b["rank"] != len(recipes):
            raise ArithmeticError("The complete native recipe or relation count differs")
        degrees = [{scalar_degrees[i] for i in recipe if i in scalar_degrees} for recipe in recipes]
        values = {i: expand(tuple(r)) for i, r in enumerate(recipes) if degrees[i]}
        tables = {}
        for label, allowed in (("quadratic", {2}), ("quartic", {4}), ("sextic", {6}), ("all", {2, 4, 6})):
            selected = [i for i, ds in enumerate(degrees) if ds & allowed]
            tables[label] = image(b, selected, values)
        if tables["sextic"]["rank"]:
            raise ArithmeticError("A level-18 spin-five source survived")
        orbit_size = len(set(permutations(w)))
        ordinary = {k: t["rank"] for k, t in tables.items()}
        ordinary["intersection"] = ordinary["quadratic"] + ordinary["quartic"] - ordinary["all"]
        ordinary["quotient"] = b["rank"] - ordinary["all"]
        ordinary["quadratic_kernel"] = tensor_dimension(w, quadratics, source_weights[2]) - ordinary["quadratic"]
        if (ordinary["quadratic_kernel"] != tensor_dimension(w, exterior_weights, source_weights[4])
                or ordinary["quartic"] != tensor_dimension(w, quartics, source_weights[4])
                or ordinary["intersection"] != 0):
            raise ArithmeticError("The quadratic commutativity relations or quartic injection fail at this weight")
        for k, r in ordinary.items():
            totals[k] += orbit_size*r
        multiplicities = {k: r - sum(v[k]*weight_multiplicity(h, w) for h, v in highest.items())
                          for k, r in ordinary.items()}
        if min(multiplicities.values()) < 0:
            raise ArithmeticError("Negative flavour multiplicity")
        highest[w] = multiplicities
        blocks.append(dict(weight=w, ordinary=ordinary, highest=multiplicities, certificates=tables))
    if (totals["all"] + totals["quotient"] != target["dimension"]
            or totals["quadratic"] > 6*sources[2] or totals["quartic"] > 15*sources[4]
            or sources[6] != 0):
        raise ArithmeticError("The scalar images exceed their full sources or target")
    for k, n in totals.items():
        dim = sum((i-j+1)*(j-l+1)*(i-l+2)//2 * counts[k] for (i,j,l),counts in highest.items())
        if n != dim:
            raise ArithmeticError("Weyl dimensions disagree with the ordinary weights")
    return dict(group="Sp3", level=30, spin=5, source_dimensions=sources, target=target["dimension"],
                level22_to_26_rank=first_rank, level22_to_26=first_map, totals=dict(totals), blocks=blocks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    record = calculate(args.repository.resolve(), args.data)
    raw = (json.dumps(record, separators=(",", ":"))+"\n").encode()
    if args.verify:
        if raw != args.verify.read_bytes():
            raise ArithmeticError("The scalar product quotient differs")
    else:
        args.out.write_bytes(raw)
    print(record["totals"])
