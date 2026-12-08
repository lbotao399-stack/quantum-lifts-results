"""Check the map between the level-22 and level-30 Cartan kernels given by two scalar factors."""
import argparse
from collections import Counter
from itertools import combinations, permutations
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from cartan_kernel import coefficient_rows
from compressed_images import setup
from product_quotient import arguments, product_rows, recipes_at
from review_three import weight_multiplicity


def flavour_multiplicities(character, target, degree):
    """Extract the target multiplicity after each source summand is tensored with a symmetric power."""
    rho = (2, 1, 0)
    symmetric_weights = [(i, j, degree-i-j) for i in range(degree+1)
                         for j in range(degree-i+1)]
    result = []
    for highest, _, copies in character["highest"]:
        if not copies:
            continue
        single = 0
        for order in permutations(rho):
            sign = (-1)**sum(i < j for i, j in combinations(order, 2))
            for shift in symmetric_weights:
                weight = tuple(w+r-o-s for w, r, o, s in zip(target, rho, order, shift))
                if min(weight) >= 0:
                    single += sign*weight_multiplicity(highest, weight)
        horizontal_strip = (sum(target)-sum(highest) == degree
                            and target[0] >= highest[0] >= target[1] >= highest[1]
                            >= target[2] >= highest[2])
        if single != int(horizontal_strip):
            raise ArithmeticError("The Weyl character and the horizontal-strip multiplicity disagree")
        result.append(dict(highest=highest, copies=copies, target_copies=copies*single))
    return result


def calculate(repository, libraries, data, folder):
    classes = setup(repository)
    with ZipFile(data / "cartan-multiplication.zip") as archive:
        cycle = json.loads(archive.read("cycle.json"))
        dual = np.asarray(json.loads(archive.read("level30-dual.json")), dtype=np.int64)
    with ZipFile(data / "level22-restriction.zip") as archive:
        source = json.loads(archive.read("5-3-3/3-kernel.json"))
        spectrum = json.loads(archive.read("spectrum.json"))
    target = json.loads((data / "cartan-kernel-933.json").read_bytes())
    group, w, rank, boundary, frame = arguments(repository, libraries, classes, folder, 3,
                                                  folder/"products-at-3.npy")
    joint = json.loads((folder/"products-at-3.json").read_bytes())
    low = tuple(cycle["weight"])
    if (low != (5, 3, 3) or w != (9, 3, 3) or group != "G2"
            or (cycle["group"], cycle["level"], cycle["spin"]) != (group, 22, 3)
            or (spectrum["group"], spectrum["level"]) != (group, 22)
            or source["group"] != group or tuple(source["weight"]) != low or source["spin"] != 3
            or target["group"] != group or tuple(target["weight"]) != w or target["spin"] != 3):
        raise ValueError("Wrong source or target cohomology")
    family, candidates = recipes_at(group, low, 3)
    _, higher_candidates = recipes_at(group, w, 3)
    recipes = [tuple(t["recipe"]) for t in cycle["terms"]]
    coeffs = [t["coefficient"] for t in cycle["terms"]]
    scalar = cycle["scalar_recipe"]
    names = [[family[j]["name"] for j in r] for r in recipes]
    if (json.loads(json.dumps(names)) != [t["names"] for t in cycle["terms"]]
            or json.loads(json.dumps(family[scalar]["name"])) != cycle["scalar_name"]
            or tuple(family[scalar]["sector"]) != (0, 2, 0, 0)
            or len(recipes) != len(set(recipes)) or not set(recipes) <= set(candidates)):
        raise ValueError("The native factors or their charges differ")
    residual = Counter()
    monomials = set()
    for c, row in zip(coeffs, coefficient_rows(group, family, recipes)):
        monomials.update(row)
        residual.update({k: c*v for k,v in row.items()})
    if any(residual.values()):
        raise ArithmeticError("The source has a nonzero integral Cartan coefficient")
    multiplied = [tuple(sorted((scalar, scalar, *r))) for r in recipes]
    if not set(multiplied) <= set(higher_candidates):
        raise ArithmeticError("A multiplied recipe has the wrong charge")
    cols = joint["columns"]
    prime = frame["prime"]
    if (joint["incoming_rank"] != rank or joint["prime"] != prime or joint["combined_rank"] != len(cols)
            or len(set(cols)) != len(cols) or dual.shape != (len(cols),) or min(dual) < 0 or max(dual) >= prime):
        raise ArithmeticError("Invalid native boundary functional")
    for start in range(0, rank, 64):
        if np.any((boundary[start:start+64][:,cols] @ dual) % prime):
            raise ArithmeticError("The functional does not annihilate every incoming basis row")
    factored = product_rows(group, libraries, classes, frame, family, multiplied, False)
    literal = product_rows(group, libraries, classes, frame, family, multiplied, True)
    if not np.array_equal(factored, literal):
        raise ArithmeticError("Literal multiplication differs from the separate native factors")
    pairings = (literal[:,cols] @ dual) % prime
    value = sum(c*int(n) for c,n in zip(coeffs, pairings)) % prime
    source_dimension, target_dimension = (len(k["relations"]) for k in (source, target))
    if not value or target_dimension != 1:
        raise ArithmeticError("Surjectivity of the indicated multiplication was not proved")
    orbit = json.loads((data / "cartan-kernel-flavour.json").read_bytes())
    if (orbit["group"], orbit["level"], orbit["spin"], tuple(orbit["highest"]),
            orbit["highest_kernel_multiplicity"]) != (group, 30, 3, w, 1):
        raise ArithmeticError("The target highest-weight line differs")
    source_spin, = (r for r in spectrum["character"] if r["spin"] == 3)
    multiplicities = flavour_multiplicities(source_spin, w, sum(w)-sum(low))
    copies = sum(r["target_copies"] for r in multiplicities)
    dimension = orbit["dimension"]
    return dict(source_weight=low, target_weight=w, source_kernel_dimension=source_dimension,
                target_kernel_dimension=target_dimension, multiplication_rank=1,
                multiplication_nullity=source_dimension-1, source_cartan_monomials=len(monomials),
                full_boundary_rank=rank, prime=prime, literal_product_coordinates=literal.size,
                product_pairings=pairings.tolist(), cycle_pairing=value,
                flavour_multiplicities=multiplicities,
                target_isotypic_domain_dimension=copies*dimension,
                target_isotypic_rank=dimension, target_isotypic_nullity=(copies-1)*dimension)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repository", "libraries", "level30-replay", "out"):
        p.add_argument("--"+name, required=True, type=Path)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    a = p.parse_args()
    result = calculate(a.repository.resolve(), a.libraries.resolve(), a.data.resolve(), a.level30_replay.resolve())
    a.out.write_text(json.dumps(result, indent=2) + "\n")
    print(result)
