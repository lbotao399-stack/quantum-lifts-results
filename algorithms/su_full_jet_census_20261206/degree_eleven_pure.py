"""Identify the degree-eleven SU(3) two-row classes by products and a translated primitive."""
import argparse
from collections import Counter
import json
from pathlib import Path

from flint import fmpq

from cartan_dressings import Diagonal
from degree_ten_census import digest, read
from low_levels import derivative, native
from cochains import as_word
from pure_rectangle_lengths import product_ranks
from review_cartan_dressings import CoordinateCheck
from review_schur_census import coefficients
from schur_census import characters
from schur_characters import branching, partitions
from schur_survivors import parity_index


def calculate(repository, data):
    names = ("su3-degree11-pure-rotations.zip", "su3-degree11-pure-review.json",
             "su3-pure-dotted-primitive.json", "su3-pure-dotted-primitive-review.json",
             "su3-degree10-census.json", "su3-degree11-level24-rotations.json",
             "su3-degree11-extended-census.json", "su3-cochains.csv.gz")
    archive, review, seed, seed_review, ten, previous, earlier, cochains = [data / name for name in names]
    check, primitive, seed_check = map(read, (review, seed, seed_review))
    if (check["archive_sha256"] != digest(archive) or check["colours"] != 3
            or (check["minor_prime"], check["check_prime"]) != (1000003, 1000033)
            or check["cochains_sha256"] != digest(cochains)
            or seed_check["certificate_sha256"] != digest(seed) or primitive["diagram"] != [5, 5]
            or set(tuple(r["diagram"]) for r in read(ten)["degree_ten"]["detected"]) != set(partitions(10))):
        raise ValueError("The two-prime ranks, primitive or degree-ten Cartan certificate differ")
    su = native(repository)
    trace = {as_word(word): fmpq(c) for word, c in primitive["trace"]}
    translations = []
    for direction, dots in enumerate(((6, 5), (5, 6))):
        weight = (*dots, 0, 0, 0)
        translated = derivative(su, trace, direction)
        diagonal = Diagonal(3, weight)
        values = diagonal.expression(translated)
        literal = CoordinateCheck(None, 3, weight, diagonal.basis)
        if not values or literal.polynomial(translated.items()) != {
                literal.monomial(k, diagonal.width, 7): v for k, v in values.items()}:
            raise ArithmeticError("The two rational diagonal evaluations of the translation differ")
        first = min(values)
        translations.append(dict(dotted=dots, trace_terms=len(translated), cartan_terms=len(values),
                                 monomial=first, coefficient=str(values[first])))

    shapes, table = coefficients(11, repository)
    counted = {tuple(row["weight"][:2]): row for row in check["weights"]}
    if sorted(counted) != [(6, 5), (7, 4)]:
        raise ValueError("The two pure dotted witnesses are incomplete")
    previous_shapes = {tuple(r["diagram"]) for r in read(previous)["additional_diagrams"]}
    previous_shapes.update(tuple(r["diagram"]) for r in read(earlier)["detected"])
    if len(previous_shapes) != 46 or previous_shapes.intersection(counted):
        raise ValueError("The two pure diagrams overlap the earlier lower bound")
    ordinary = characters(cochains, 9)
    # A positive-degree invariant first appears at degree two. Thus both
    # factors of any proper product at degree eleven have degree at most nine.
    factor_parities = []
    for i in range(7):
        for j in range(6):
            if 2 <= i+j <= 9:
                negative, positive = parity_index(ordinary[i, j, 0, 0, 0], i+j)
                if negative or positive < 0:
                    raise ArithmeticError("A negative proper factor can reach the translated seed")
                factor_parities.append([i, j, negative, positive])
    ranks = {w: product_ranks(su, w, 3) for w in ((6, 5), (7, 4), (8, 3))}
    rows = []
    permanent, products = Counter(), Counter()
    for shape, record in sorted(counted.items()):
        a, b = shape
        if tuple(record["weight"]) != (*shape, 0, 0, 0) or [r["length"] for r in record["lengths"]] != list(range(1, 12)):
            raise ValueError("Unexpected weight or length in the native certificate")
        copies = {}
        for row in record["lengths"]:
            y = row["length"]
            cyclic_products = (ranks[shape].get(y, {}).get("diagonal_rank", 0)
                               - ranks[a+1, b-1].get(y, {}).get("diagonal_rank", 0))
            total = row["cochains"] - row["incoming"] - row["outgoing"]
            translated = int(shape == (6, 5) and y == 7)
            if (row["kernel_upper"] or row["cochains"] != row["incoming"] + row["joint"]
                    or cyclic_products < 0 or total != cyclic_products + translated):
                raise ArithmeticError(("The explicit classes do not attain the rank bound", shape, y))
            if total:
                copies[y] = dict(products=cyclic_products, translated_seed=translated)
        multiplicity = sum(r["products"] for r in copies.values())
        column = shapes.index(shape)
        levels = Counter()
        for weight, values in table.items():
            n = branching(weight).get(shape, 0)
            if values[column] != n:
                raise ArithmeticError("The signed cycle and tableau characters differ")
            if n:
                levels[22 + sum(weight[:2])] += n
        for level, n in levels.items():
            products[level] += n * multiplicity
            permanent[level] += n * (multiplicity + int(shape == (6, 5)))
        rows.append(dict(diagram=shape, by_length=copies, character_by_level=dict(sorted(levels.items()))))
    increase = sum(n for level, n in permanent.items() if level <= 30)
    return dict(colours=3, degree=11, diagrams=rows, translations=translations,
                factor_parities_at_6_5=factor_parities,
                input_sha256={name: digest(data / name) for name in names},
                ordinary_product_ranks={str(w): value for w, value in ranks.items()},
                permanent_by_level=dict(sorted(permanent.items())), permanent=permanent.total(),
                proper_product_dimensions=products.total(), increase_through_30=increase,
                degree_eleven_permanent_through_30=read(previous)["degree_eleven_permanent_lower"] + increase)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(), args.data)
    raw = (json.dumps(result, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The degree-eleven pure diagram receipt differs")
    print(result["permanent"], result["proper_product_dimensions"], result["increase_through_30"])
