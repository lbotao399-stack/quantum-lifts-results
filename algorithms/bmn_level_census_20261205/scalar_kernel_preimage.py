"""Factor the native spin-three (9,3,3) Cartan-kernel generator through lower scalar sources."""
import argparse
from collections import Counter
from functools import lru_cache
import json
from pathlib import Path
from zipfile import ZipFile

from compressed_images import setup
from flavour_spectrum import flavour_weights
from product_quotient import expand_recipe, recipes_at
from review_product_restriction import review
from review_symplectic_product_character import diagonal_factors, multiply


def calculate(repository, data):
    setup(repository)
    from fortuity.bmn.words import Q_expr, mul_expr
    from protected import graph_expr

    group, weight, spin = "Sp3", (9, 3, 3), 3
    with ZipFile(data / "middle-Sp3-9-3-3.zip") as archive:
        products = json.loads(archive.read("3/native-products.json"))
        boundary = json.loads(archive.read("4/review.json"))
    audited = review(repository, products)
    if (audited["rank"], audited["kernel"], products["product_rank"]) != (78, 1, 79):
        raise ValueError("Expected the complete (9,3,3) symplectic product basis")
    if (products["incoming_rank"], products["boundary_determinant"]) != (
            boundary["outgoing_lower"], boundary["determinant"]):
        raise ValueError("The product certificate has a different native boundary")
    relation, = products["cartan"]["relations"]
    replacement = relation["noncommuting_determinant"]
    if not replacement:
        raise ArithmeticError("The target relation has zero native replacement determinant")

    family, _ = recipes_at(group, weight, spin)
    factors = diagonal_factors(family)

    @lru_cache(maxsize=1024)
    def diagonal(recipe):
        if not recipe:
            return {0: 1}
        return multiply(diagonal(recipe[:-1]), factors[recipe[-1]])

    terms = Counter()
    for i, coefficient in relation["terms"]:
        for c, raw in products["witnesses"][i]:
            terms[tuple(raw)] += coefficient*c
    terms = {recipe: c for recipe, c in terms.items() if c}
    preimages = {}
    direct = Counter()
    for recipe, c in terms.items():
        choices = [i for i in recipe if family[i]["name"][0] == "u"]
        if not choices:
            raise ArithmeticError("A target term has no scalar factor")
        scalar = min(choices, key=lambda i: (family[i]["name"][1], i))
        rest = list(recipe)
        rest.remove(scalar)
        row = preimages.setdefault(scalar, {})
        row[tuple(rest)] = c
        direct.update({w: c*v for w, v in expand_recipe(family, recipe).items()})

    rebuilt = Counter()
    cartan = Counter()
    blocks = []
    for scalar, row in sorted(preimages.items()):
        degree = family[scalar]["name"][1]
        level = 30 - 2*degree
        source_weight = tuple(w-v for w, v in zip(weight, family[scalar]["sector"][1:], strict=True))
        _, allowed = recipes_at(group, source_weight, spin)
        if not set(row).issubset(allowed):
            raise ArithmeticError("An extracted factor has an inadmissible native source")
        with ZipFile(data / f"sp3-level{level}-native.zip") as archive:
            spectrum = json.loads(archive.read("spectrum.json"))
        source_dimension = sum(col["cohomology"][spin]*flavour_weights(tuple(col["weight"]))[source_weight]
                               for col in spectrum["columns"])
        source = Counter()
        restricted = Counter()
        for recipe, c in row.items():
            source.update({w: c*v for w,v in expand_recipe(family, recipe).items()})
            restricted.update({m: c*v for m,v in diagonal(recipe).items()})
        source = {w:c for w,c in source.items() if c}
        if graph_expr(Q_expr(source)):
            raise ArithmeticError("A lower-level source fails native closure")
        factor = {w:c for (_,w),c in family[scalar]["expr"].items()}
        rebuilt.update({w:c for (_,w),c in graph_expr(mul_expr(factor,source)).items()})
        cartan.update(multiply(factors[scalar], restricted))
        blocks.append(dict(scalar=family[scalar]["name"], source_level=level, source_weight=source_weight,
                           source_dimension=source_dimension, source_cartan_terms=sum(c!=0 for c in restricted.values()),
                           terms=sorted((list(r), c) for r,c in row.items())))
    native = {w:c for w,c in direct.items() if c}
    if not native or native != {w:c for w,c in rebuilt.items() if c} or any(cartan.values()):
        raise ArithmeticError("The literal reassembly or full Cartan cancellation fails")
    return dict(group=group, level=30, spin=spin, weight=weight, factored_recipes=len(terms),
                native_trace_terms=len(native), native_replacement_determinant=replacement,
                native_prime=products["prime"], flavour_dimension=sum(flavour_weights(weight).values()),
                preimages=blocks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(), args.data)
    raw = (json.dumps(result, separators=(",", ":"))+"\n").encode()
    if args.verify:
        if args.verify.read_bytes() != raw:
            raise ArithmeticError("The native scalar preimages differ")
    else:
        args.out.write_bytes(raw)
    print(result["factored_recipes"], result["native_trace_terms"], result["flavour_dimension"],
          result["native_replacement_determinant"])
