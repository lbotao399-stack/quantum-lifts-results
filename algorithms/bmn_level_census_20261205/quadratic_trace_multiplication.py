"""Recover the two exceptional (6,6,3) spin-three classes from their level-22 factors."""
import argparse
from collections import Counter
from itertools import combinations, permutations
import json
from pathlib import Path
from zipfile import ZipFile

from flint import fmpz_mat

from cartan_kernel import coefficient_rows
from compressed_images import setup
from level_coverage import coverage
from middle_spins import read
from native_highest_products import literal_cycles
from product_quotient import expand_recipe, recipes_at
from review_three import weight_multiplicity


def divide(terms, xx, xy, yy):
    polynomial = Counter()
    for c, recipe in terms:
        polynomial[tuple(recipe)] += c
    quotient = Counter()
    for power in range(max(r.count(xx) for r in polynomial), 0, -1):
        for recipe, c in list(polynomial.items()):
            if not c or recipe.count(xx) != power or yy not in recipe:
                continue
            rest = list(recipe)
            rest.remove(xx)
            rest.remove(yy)
            quotient[tuple(rest)] += c
            polynomial[recipe] -= c
            polynomial[tuple(sorted((*rest, xy, xy)))] += c
    if any(polynomial.values()):
        raise ArithmeticError("The integral product has a nonzero remainder")
    return [[c, list(recipe)] for recipe, c in sorted(quotient.items()) if c]


def flavour_orbit(minor, character, target):
    from fortuity.bmn.words import charges_of_content, content
    from hw_extremal import action

    highest = (2, 2, 0)
    vectors = {highest: minor}
    pending = [highest]
    while pending:
        weight = pending.pop()
        for i in (0, 1):
            image = action(vectors[weight], i+1, i)
            if not image:
                continue
            child = tuple(n - int(j == i) + int(j == i+1) for j, n in enumerate(weight))
            if any(paths or charges_of_content(content(words)) != (0, *child) for paths, words in image):
                raise ArithmeticError("The lowered trace polynomial has the wrong weight")
            if child in vectors:
                first = next(iter(vectors[child]))
                old = vectors[child]
                if set(old) != set(image) or any(image[k]*old[first] != old[k]*image[first] for k in old):
                    raise ArithmeticError("The scalar orbit has a second vector at one weight")
                continue
            vectors[child] = image
            pending.append(child)
    # The representation (2,2,0) is the determinant squared times the dual symmetric square.
    expected = {(2-i, 2-j, i+j) for i in range(3) for j in range(3-i)}
    if set(vectors) != expected:
        raise ArithmeticError("The six native scalar weights differ from the dual symmetric square")
    cartan_counts = []
    for weight, vector in sorted(vectors.items()):
        polynomial, = coefficient_rows("G2", [{"expr": vector}], [(0,)])
        if not polynomial:
            raise ArithmeticError("The scalar orbit vanished on the colour Cartan")
        cartan_counts.append([list(weight), len(polynomial)])

    rho = (2, 1, 0)
    contributions = []
    for weight, copies, kernel in character["highest"]:
        multiplicity = 0
        for order in permutations(rho):
            sign = (-1)**sum(i < j for i, j in combinations(order, 2))
            for shift in vectors:
                ordinary = tuple(t + r - o - s for t, r, o, s in zip(target, rho, order, shift))
                multiplicity += sign * weight_multiplicity(weight, ordinary)
        first, second, third = (i+2 for i in weight)
        strip = (sum(weight)+4 == sum(target) and
                 first >= target[0] >= second >= target[1] >= third >= target[2])
        if multiplicity != int(strip):
            raise ArithmeticError("The tensor character and the dual Pieri rule differ")
        if multiplicity:
            contributions.append([weight, copies, kernel])
    return cartan_counts, contributions


def calculate(repository, data):
    setup(repository)
    from fortuity.bmn.words import Q_expr, mul_expr
    from hw_extremal import action
    from protected import graph_expr

    with ZipFile(data/"middle-G2-6-6-3.zip") as archive:
        scope, _, target = read(archive)
    if (scope["group"] != "G2" or scope["weight"] != [6,6,3] or target["spin"] != 3
            or target["product_rank"] != 2):
        raise ValueError("The two native target classes are required")
    block, = (b for b in coverage(repository,data,"G2")["blocks"]
              if tuple(b["weight"]) == (6,6,3) and b["spin"] == 3)
    if block["cohomology"] != 2:
        raise ArithmeticError("The target cohomology dimension is incomplete")
    with ZipFile(data/"level22-restriction.zip") as archive:
        spectrum = json.loads(archive.read("spectrum.json"))
    character, = (r for r in spectrum["character"] if r["spin"] == 3)
    _, source_dimension, source_kernel = next(r for r in character["highest"] if r[0] == [4,4,3])
    family, candidates = recipes_at("G2",(4,4,3),3)
    _, higher = recipes_at("G2",(6,6,3),3)
    names = [g["name"] for g in family]
    xx, xy, yy = [names.index(("u",2,pair)) for pair in ((0,0),(0,1),(1,1))]
    minor = Counter(expand_recipe(family,(xx,yy)))
    minor.subtract(expand_recipe(family,(xy,xy)))
    minor = {w: c for w,c in minor.items() if c}
    graph = {((),w):c for w,c in minor.items()}
    if Q_expr(minor) or any(action(graph,i,i+1) for i in (0,1)):
        raise ArithmeticError("The quadratic trace minor fails the highest-weight cycle equations")
    divided = [divide(terms,xx,xy,yy) for terms in target["witnesses"]]
    sources, _ = literal_cycles(family, set(map(tuple,candidates)), divided, (4,4,3), 3)
    targets, _ = literal_cycles(family, set(map(tuple,higher)), target["witnesses"], (6,6,3), 3)
    if len(sources) != 2 or len(targets) != 2:
        raise ArithmeticError("Missing integral representative")
    for (_,_,source), (_,_,expected) in zip(sources,targets,strict=True):
        actual = graph_expr(mul_expr(minor,source))
        if actual != {((),w):c for w,c in expected.items()}:
            raise ArithmeticError("Native graded multiplication differs from integral division of the recipes")
    cartan = [next(coefficient_rows("G2",[{"expr": {((),w):c for w,c in src.items()}}],[(0,)]))
              for _,_,src in sources]
    monomials = sorted(set().union(*cartan))
    table = fmpz_mat([[r.get(m,0) for m in monomials] for r in cartan])
    relation, = target["cartan"]["relations"]
    terms = dict(relation["terms"])
    if (set(terms) != {0,1} or table.rank() != 1
            or not (fmpz_mat([[terms[0],terms[1]]])*table).is_zero()
            or not relation["noncommuting_determinant"]):
        raise ArithmeticError("The lifted integral Cartan relation is missing")
    orbit, contributing = flavour_orbit(graph, character, (6,6,3))
    # (6,6,3) has flavour dimension ten. Check the dimension by summing all ordinary weights.
    flavour_dimension = sum(weight_multiplicity((6,6,3), (i,j,15-i-j))
                            for i in range(16) for j in range(16-i))
    if flavour_dimension != (6-6+1)*(6-3+1)*(6-3+2)//2:
        raise ArithmeticError("The two dimension counts disagree")
    full_domain = flavour_dimension * sum(copies for _, copies, _ in contributing)
    restricted_domain = flavour_dimension * sum(kernel for _, _, kernel in contributing)
    return dict(group="G2", spin=3, source_level=22, source_weight=[4,4,3],
                target_level=30, target_weight=[6,6,3], quadratic_factors=[xx,xy,yy],
                source_witnesses=divided, source_trace_words=[len(src) for _,_,src in sources],
                target_trace_words=[len(src) for _,_,src in targets], source_cartan_columns=len(monomials),
                source_cartan_rank=table.rank(), source_cartan_relation=[terms[0],terms[1]],
                native_prime=target["prime"], native_determinant=target["determinant"],
                kernel_determinant=relation["noncommuting_determinant"],
                source_dimension=source_dimension, target_dimension=2, multiplication_rank=2,
                multiplication_nullity=source_dimension-2, source_kernel_dimension=source_kernel,
                target_kernel_dimension=1, kernel_multiplication_rank=1,
                kernel_multiplication_nullity=source_kernel-1,
                scalar_orbit_cartan_columns=orbit, contributing_highest_weights=contributing,
                target_flavour_dimension=flavour_dimension,
                isotypic_domain=full_domain, isotypic_rank=2*flavour_dimension,
                isotypic_nullity=full_domain-2*flavour_dimension,
                restricted_isotypic_domain=restricted_domain, restricted_isotypic_rank=flavour_dimension,
                restricted_isotypic_nullity=restricted_domain-flavour_dimension)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    out = p.add_mutually_exclusive_group(required=True)
    out.add_argument("--verify", type=Path)
    out.add_argument("--out", type=Path)
    a = p.parse_args()
    record = calculate(a.repository.resolve(), a.data)
    if a.verify:
        if record != json.loads(a.verify.read_bytes()):
            raise ArithmeticError("The multiplication certificate differs")
    else:
        a.out.write_text(json.dumps(record, separators=(",",":"))+"\n")
    print(record["source_dimension"], record["multiplication_rank"], record["kernel_multiplication_rank"])
