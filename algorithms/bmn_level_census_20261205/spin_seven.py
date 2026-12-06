"""Recover the full flavour character of the level-30 spin-seven cohomology."""
import argparse
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from pathlib import Path
from zipfile import ZipFile

def product_character():
    # The cubic monomials in w_2 have a symmetric set of three flavour labels.
    # v_2 has nine matrix components with exactly one formal trace relation.
    weights = Counter()
    for triple in combinations_with_replacement(range(3), 3):
        base = tuple(4 + triple.count(i) for i in range(3))
        for row, column in product(range(3), repeat=2):
            weight = tuple(n + (i == row) - (i == column) for i, n in enumerate(base))
            weights[weight] += 1
        weights[base] -= 1
    return weights


def verify_balanced(packet, review, top, group):
    basis = review["spin_seven"]
    products = basis["products"]
    upper = next(r for r in top["rows"] if r["spin"] == 8)
    if (not upper["complete"] or upper["cohomology_upper"] != 0 or not basis["complete"]
            or group != packet["group"] or group != review["group"] or group != top["group"]
            or group != basis["group"] or packet["level"] != top["level"] or top["level"] != 30
            or packet["weight"] != [5, 5, 5] or review["weight"] != packet["weight"]
            or top["weight"] != packet["weight"] or packet["spin"] != 7 or review["spin"] != 7
            or review["prime"] != packet["prime"] or packet["prime"] != 251
            or not 0 < review["determinant"] == packet["determinant"] < packet["prime"]
            or len(packet["witnesses"]) != packet["rank_lower"]
            or not review["rank"] == packet["rank_lower"] == basis["outgoing"]
            or basis["incoming"] != upper["outgoing"]
            or basis["dimension"] - basis["incoming"] - basis["outgoing"] != 8
            or not basis["cohomology_upper"] == basis["proper_lower"] == len(products["witnesses"]) == 8):
        raise ArithmeticError("Incompatible balanced spin-seven certificates")
    for word in products["witnesses"]:
        if sorted(name[:2] for name in word) != [["v", 2], ["w", 2], ["w", 2], ["w", 2]]:
            raise ValueError("The balanced witnesses must lie in the specified flavour module")


def highest_weights(ordinary, weights):
    from review_three import weight_multiplicity

    rho = (2, 1, 0)
    highest = {}
    for weight in weights:
        multiplicity = 0
        for shift in permutations(rho):
            sign = (-1) ** sum(i < j for i, j in combinations(shift, 2))
            shifted = tuple(x + y - z for x, y, z in zip(weight, rho, shift))
            multiplicity += sign * ordinary[shifted]
        if multiplicity < 0:
            raise ArithmeticError("Negative highest-weight multiplicity")
        highest[weight] = multiplicity
    # Independently reconstruct every ordered weight in the homogeneous character.
    degree, = {sum(w) for w in weights}
    for i in range(degree+1):
        for j in range(degree+1-i):
            weight = (i, j, degree-i-j)
            rebuilt = sum(n * weight_multiplicity(w, weight) for w, n in highest.items() if n)
            if rebuilt != ordinary[weight]:
                raise ArithmeticError(("Flavour character mismatch", weight))
    return highest


def decompose(repository, folder, group):
    from compressed_images import setup
    from review_three import products
    from three_flavour_products import proper_products

    setup(repository)
    with ZipFile(folder / "spin-seven.zip") as archive:
        boundary = json.loads(archive.read(f"{group}/boundary.json"))
        review = json.loads(archive.read(f"{group}/review.json"))
    with ZipFile(folder / "balanced.zip") as archive:
        top = json.loads(archive.read(f"{group}/top-review.json"))
    verify_balanced(boundary, review, top, group)
    with ZipFile(folder / f"{group}.zip") as archive:
        characters = json.loads(archive.read("characters.json"))
    weights = [tuple(col["weight"]) for col in characters["columns"]]
    ordinary = product_character()
    if sum(ordinary.values()) != 80 or ordinary[5, 5, 5] != 8:
        raise ArithmeticError("Wrong cubic-product character")
    highest = highest_weights(ordinary, weights)
    rows = []
    for weight in weights:
        receipt = proper_products(group, weight, 7, 12, 2026120608)
        rank = products(group, weight, receipt)
        if rank != ordinary[weight]:
            raise ArithmeticError(("Cartan products do not reach the flavour dimension", weight))
        rows.append(dict(weight=weight, ordinary=rank, highest=highest[weight], products=receipt))
    return dict(group=group, level=30, spin=7, total_dimension=sum(ordinary.values()), columns=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    results = [decompose(args.repository.resolve(), args.data, group) for group in ("G2", "Sp3")]
    args.out.write_text(json.dumps(results, separators=(",", ":")) + "\n")
    for result in results:
        print(result["group"], [(r["weight"], r["highest"]) for r in result["columns"] if r["highest"]])
