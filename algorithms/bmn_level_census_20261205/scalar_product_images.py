"""Compute the level-30 images of powers of the native first-flavour quadratic trace."""
import argparse
from collections import Counter
from functools import lru_cache
import json
from pathlib import Path
from zipfile import ZipFile

from flint import nmod_mat

from compressed_images import setup
from flavour_spectrum import flavour_weights
from product_quotient import recipes_at
from review_symplectic_product_character import diagonal_factors, multiply
from symplectic_product_character import pack


def leading_columns(rows, prime):
    basis = {}
    for row in rows:
        values = {m: c % prime for m, c in row.items() if c % prime}
        while values:
            monomial = max(values)
            coeff = values[monomial]
            if monomial not in basis:
                inverse = pow(coeff, -1, prime)
                basis[monomial] = {m: c * inverse % prime for m, c in values.items()}
                break
            for m, c in basis[monomial].items():
                new = (values.get(m, 0) - coeff * c) % prime
                if new:
                    values[m] = new
                else:
                    values.pop(m)
        else:
            raise ArithmeticError("Dependent source product")
    return sorted(basis, reverse=True)


def product_minors(packet, expand, scalar_power):
    prime = packet["prime"]
    rows = []
    for witness in packet["witnesses"]:
        row = Counter()
        for coefficient, recipe in witness:
            row.update({m: coefficient * c for m, c in expand(tuple(recipe)).items()})
        rows.append({m: c for m, c in row.items() if c})
    rank = len(rows)
    published = [pack(m) for m in packet["monomials"]]
    if (rank != packet["rank"] or len(set(published)) != len(published)
            or len(published) != rank or prime != 1000003 or not rank):
        raise ValueError("Invalid source coefficient minor")

    def determinant(table, columns):
        return int(nmod_mat([[row.get(m, 0) % prime for m in columns] for row in table], prime).det())

    if determinant(rows, published) != packet["determinant"] or not packet["determinant"]:
        raise ArithmeticError("The six diagonal entries give a different source determinant")
    columns = leading_columns(rows, prime)
    before = determinant(rows, columns)
    lead = max(scalar_power)
    multiplied = [multiply(scalar_power, row) for row in rows]
    after = determinant(multiplied, [m + lead for m in columns])
    if not after or after != before * pow(scalar_power[lead], rank, prime) % prime:
        raise ArithmeticError("The multiplied coefficient minor differs from its leading-term formula")
    return dict(weight=packet["weight"], spin=packet["spin"], rank=rank,
                source_determinant=before, image_determinant=after)


def source(archive_path, expand, scalar):
    with ZipFile(archive_path) as archive:
        spectrum = json.loads(archive.read("spectrum.json"))
        characters = json.loads(archive.read("characters.json"))
        level = spectrum["level"]
        if (level not in (18, 22, 26) or characters["level"] != level
                or characters["group"] != spectrum["group"] or spectrum["group"] != "Sp3"):
            raise ValueError("Expected a symplectic source for multiplication to level 30")
        degree = level // 2
        weights = [(i, j, degree-i-j) for i in range(degree, -1, -1)
                   for j in range(min(i, degree-i), -1, -1) if degree-i-j <= j]
        if [tuple(c["weight"]) for c in characters["columns"]] != weights:
            raise ValueError("The source character omits or repeats a highest weight")
        power = (30 - level) // 4
        multiplier = {0: 1}
        for _ in range(power):
            multiplier = multiply(scalar, multiplier)
        images = Counter()
        checks = []
        for column, char in zip(spectrum["columns"], characters["columns"], strict=True):
            weight = tuple(column["weight"])
            if list(weight) != char["weight"]:
                raise ValueError("Source character and cohomology weights differ")
            ranks = column["outgoing_ranks"]
            if (len(ranks) != level//3 + 1 or ranks[0] != 0 or min(ranks) < 0
                    or [b["spin"] for b in char["blocks"]] != list(range(len(ranks)))):
                raise ValueError("The source spin or boundary inventory is incomplete")
            tag = "-".join(map(str, weight))
            for spin, (block, dimension) in enumerate(zip(char["blocks"], column["cohomology"], strict=True)):
                incoming = ranks[spin+1] if spin+1 < len(ranks) else 0
                if block["dimension"] - ranks[spin] - incoming != dimension or dimension < 0:
                    raise ArithmeticError("The adjacent native ranks give a different source dimension")
                if dimension:
                    packet = json.loads(archive.read(f"{tag}/{spin}-products.json"))
                    if (packet["group"], packet["weight"], packet["spin"], packet["rank"]) != (
                            "Sp3", list(weight), spin, dimension):
                        raise ValueError("Source cohomology is missing its injective Cartan product basis")
                    checks.append(product_minors(packet, expand, multiplier))
                    for ordinary, multiplicity in flavour_weights(weight).items():
                        i, j, k = ordinary
                        images[spin, (i+2*power, j, k)] += dimension * multiplicity
        totals = [sum(n for (s, _), n in images.items() if s == spin)
                  for spin in range(len(spectrum["spin_dimensions"]))]
        if totals != spectrum["spin_dimensions"]:
            raise ArithmeticError("Ordinary weights do not reconstruct the full native source")
    return images, dict(level=level, power=power, spin_ranks=totals, minors=checks)


def target_character(folder):
    target = Counter()
    for spin, name in ((1, "first-spin-Sp3-image"), (3, "product-character-Sp3-3"),
                       (5, "product-character-Sp3-5"), (7, "restriction-Sp3-7")):
        record = json.loads((folder / (name+".json")).read_bytes())
        if (record["group"], record["level"], record["spin"]) != ("Sp3", 30, spin):
            raise ValueError("Unexpected level-30 product character")
        if spin == 1:
            highest = [(b["weight"], b["products"]["rank"]) for b in record["blocks"]]
        elif spin == 7:
            highest = [(b["weight"], b["rank"]) for b in record["blocks"]]
        else:
            highest = record["highest"]
        for weight, rank in highest:
            if rank:
                for w, n in flavour_weights(weight).items():
                    target[spin, w] += n * rank
        if sum(n for (s, _), n in target.items() if s == spin) != record.get("rank", record.get("dimension")):
            raise ArithmeticError("The highest-weight and ordinary product dimensions differ")
    return target


def calculate(repository, folder, archives):
    setup(repository)
    family, _ = recipes_at("Sp3", (2, 0, 0), 0)
    factors = diagonal_factors(family)
    scalar_index, = (i for i, g in enumerate(family) if tuple(g["sector"]) == (0, 2, 0, 0))
    scalar = factors[scalar_index]
    if (family[scalar_index]["expr"] != {((), ((0, 0),)): 2}
            or scalar != {2 << (9+4*i): 4 for i in range(3)}):
        raise ArithmeticError("The native quadratic trace or its Cartan normalization differs")

    @lru_cache(maxsize=512)
    def expand(recipe):
        if not recipe:
            return {0: 1}
        return multiply(expand(recipe[:-1]), factors[recipe[-1]])

    spaces = {}
    sources = []
    for archive in archives:
        image, record = source(archive, expand, scalar)
        level = record["level"]
        if level in spaces:
            raise ValueError("Duplicate source level")
        spaces[level] = image
        sources.append(record)
    spaces[30] = target_character(folder)
    levels = sorted(spaces)
    rows = []
    for (spin, weight) in sorted(set().union(*spaces.values())):
        row = [spaces[level][spin, weight] for level in levels]
        if row != sorted(row):
            raise ArithmeticError("Scalar images fail inclusion at an ordinary weight")
        rows.append([spin, weight, row])
    return dict(group="Sp3", target_level=30, levels=levels, coefficient_prime=1000003,
                sources=sorted(sources, key=lambda s: s["level"]), ordinary_weights=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", required=True, type=Path)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    parser.add_argument("archives", type=Path, nargs="+")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(), args.data, args.archives)
    raw = (json.dumps(result, separators=(",", ":"))+"\n").encode()
    if args.verify:
        if args.verify.read_bytes() != raw:
            raise ArithmeticError("The level-30 scalar product images differ")
    else:
        args.out.write_bytes(raw)
    for record in result["sources"]:
        print(record["level"], record["power"], record["spin_ranks"], len(record["minors"]))
