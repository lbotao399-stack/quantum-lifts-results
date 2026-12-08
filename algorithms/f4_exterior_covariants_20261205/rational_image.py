"""Evaluate any entry of the complete native incoming matrix over the rationals."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
import gzip
from itertools import combinations, permutations, product
import json
from math import prod
from hashlib import sha256
from pathlib import Path
import random

import numpy as np

from incoming_matrix import FAMILIES, HERE, MIDDLE, SEEDS, source
from flavour import highest_two
from coupling import highest
from middle_polarization import substitutions
from native_action import bracket, components, graph, trace
from native_two import graph_word, trace_word


@cache
def packet(family):
    raw = source(family, HERE / "data").read_bytes()
    contents = json.loads(gzip.decompress(raw))
    return {k: contents[k] for k in ("shape", "recipes", "exchange") if k in contents}


@cache
def positions():
    result = []
    for component, shape in enumerate(("4431", "4332")):
        raw = (MIDDLE / f"middle-{shape}.json.gz").read_bytes()
        pivots = json.loads(gzip.decompress(raw))["pivots"]
        result.extend((component, SEEDS[pos // 52], pos % 52) for pos in pivots)
    return result


def signed_permutation(order):
    return (-1) ** sum(i > j for n, i in enumerate(order) for j in order[n+1:])


@cache
def transformed_wedge(transform, labels):
    terms = []
    for new in combinations(range(4), len(labels)):
        determinant = sum(signed_permutation(order) * prod(transform[i][j] for i, j in zip(labels, order))
                          for order in permutations(new))
        if determinant:
            terms.append((new, determinant))
    return terms


def change_fields(polynomial, transform, weight, result):
    for columns, coefficient in polynomial.items():
        for factors in product(*(transformed_wedge(transform, col) for col in columns)):
            labels, factors = zip(*factors)
            result[labels] += weight * coefficient * prod(factors)


@cache
def resolved_terms(family):
    bank = packet(family)
    shape = tuple(map(int, bank["shape"]))
    second = not family.startswith("third-")
    raw = {(2, 3): Counter(), (1, 2): Counter()}
    if second:
        for weight, (left, right), columns in highest_two(shape, bank["exchange"])["terms"]:
            if tuple(right) in raw:
                raw[tuple(right)][tuple(map(tuple, columns)) + (tuple(left),)] += 2 * weight
    else:
        for weight, triple, columns in highest(shape, 3)["terms"]:
            for n, label in enumerate(triple):
                pair = tuple(triple[:n] + triple[n+1:])
                if pair in raw:
                    raw[pair][tuple(map(tuple, columns)) + ((label,),)] += (-1)**n * weight
    # First evaluate the original marked coefficients. To remove the (4,4,3,1)
    # contribution to 4 g12, substitute the integral flavour changes in g23.
    other = Counter({key: 4 * value for key, value in raw[1, 2].items()})
    for transform, weight in substitutions("4431")[1, 2].items():
        change_fields(raw[2, 3], transform, -weight, other)
    result = []
    for terms in (raw[2, 3], other):
        cleaned = {key: int(v) for key, v in terms.items() if v}
        if any(v != cleaned.get(key, 0) for key, v in terms.items()):
            raise ArithmeticError("Nonintegral resolved flavour coefficient")
        result.append(cleaned)
    return result


@cache
def native_data():
    return components()


@cache
def fields_at(seed):
    native, _ = native_data()
    rng = random.Random(seed)
    coefficients = np.array([[rng.randrange(-3, 4) for _ in range(52)] for _ in range(4)])
    return (coefficients @ native.reshape(52, -1)).reshape(4, 26, 26)


def entry(family, row, column):
    bank = packet(family)
    if not 0 <= row < len(bank["recipes"]) or not 0 <= column < 3720:
        raise ValueError("The requested row or middle coordinate is outside its native frame")
    recipe = bank["recipes"][row]
    component, seed, colour = positions()[column]
    fields = fields_at(seed)
    native, bases = native_data()
    test = native[colour]
    sums = defaultdict(lambda: np.zeros((26, 26), dtype=np.int64))
    third = family.startswith("third-")
    for term, weight in resolved_terms(family)[component].items():
        marked = term[-1]
        action = (bracket(fields[marked[0]], test) if third
                  else bracket(fields[marked[0]], fields[marked[1]]))
        sums[term[:-1]] += weight * action
    result = Fraction()
    for columns, inserted in sums.items():
        if third:
            v = (trace(recipe, columns, fields, inserted) if "traces" in recipe
                 else graph(recipe, columns, fields, inserted, bases))
        else:
            parity = bank["exchange"]
            v = (trace_word(recipe, columns, fields, inserted, test, parity) if "arms" in recipe
                 else graph_word(recipe, columns, fields, inserted, test, parity, bases))
        result += v
    return result


def check_archives(archives):
    from image_flavour import exterior_coefficients, third_coefficients

    checks = {}
    for k, name in enumerate(FAMILIES):
        b = packet(name)
        expected = (third_coefficients(b["shape"]) if name.startswith("third-")
                    else exterior_coefficients(b["shape"], b["exchange"]))
        if tuple(resolved_terms(name)) != tuple(expected):
            raise ArithmeticError("Polarization and Lie-algebra lowering disagree for " + name)
        raw = gzip.decompress((archives / f"{name}.u16.gz").read_bytes())
        residues = np.frombuffer(raw, dtype="<u2").reshape(len(b["recipes"]), 3720)
        recipes = b["recipes"]
        first_graph = next(i for i, recipe in enumerate(recipes) if "width" in recipe)
        selected = (0, first_graph, len(recipes) - 1)
        samples = []
        for i, row in enumerate(selected):
            for block, start, size in ((0, 0, 1851), (1, 1851, 1869)):
                column = start + ((787 * k + 541 * i + 173 * block + 127) % size)
                exact = entry(name, row, column)
                mod = exact.numerator * pow(exact.denominator, -1, 1009) % 1009
                if int(residues[row, column]) != mod:
                    raise ArithmeticError(("Rational entry disagrees with native matrix", name, row, column))
                samples.append([row, column, str(exact), mod])
        checks[name] = {"rational_entries": samples, "coordinate_sha256": sha256(raw).hexdigest()}
        print(name, len(samples), "exact coordinates", flush=True)
    return checks


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    get = commands.add_parser("entry")
    get.add_argument("family", choices=FAMILIES)
    get.add_argument("row", type=int)
    get.add_argument("column", type=int)
    verify = commands.add_parser("check")
    verify.add_argument("--archives", type=Path, required=True)
    verify.add_argument("--write", type=Path)
    args = parser.parse_args()
    if args.command == "entry":
        print(entry(args.family, args.row, args.column))
    else:
        report = check_archives(args.archives)
        if args.write:
            args.write.write_text(json.dumps(report, separators=(",", ":")) + "\n")
        elif report != json.loads((HERE / "data" / "incoming-rational-checks.json").read_bytes()):
            raise ArithmeticError("The independent rational entry receipts changed")
