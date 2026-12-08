#!/usr/bin/env python3
"""Generate native stable cycles and exact finite-colour Cartan certificates.

Connected cycles are first-jet traces followed by the unchanged native
supertranslations. Their complete character bounds select a small stable
basis. Products are assembled before solving the full even raising kernel.
Finite Cartan coordinates are exact distinct-colour orbit coefficients,
obtained by summing every set partition of the trace factors. No matrix
evaluation frame, finite identity answer, or target generator is supplied.
"""
from collections import Counter
from functools import lru_cache
import argparse
import hashlib
from itertools import product
import json
import math
from pathlib import Path
import resource
import time

from flint import fmpz_mat, nmod_mat

from quantum_inventory import single_trace_coefficient, stable_highest_weight, stable_weight_character
from universal_cartan import cartan, cartan_trace, cartan_word, odd


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def clean(row):
    return {word: value for word, value in row.items() if value}


def power_sum_canonical(word):
    # The coefficient already contains the original native2 per trace.
    # Here only the abstract power-sum product is being reordered.
    coefficient, key = cartan_word(word)
    return coefficient // (2 ** len(word)), key


def translation_letter(letter, direction):
    # Exactly translation_controls.translation_letter, in native units.
    a, b, theta = letter
    if direction == 0:
        return (a + 1, b, theta), a + 1
    if direction == 1:
        return (a, b + 1, theta), b + 1
    index = direction - 2
    if index in theta:
        return None
    factor = (-1) ** (len(theta) + sum(value < index for value in theta))
    return (a, b, tuple(sorted(theta + (index,)))), factor


def translation(row, direction):
    result = Counter()
    for word, coefficient in row.items():
        preceding = 0
        for trace_index, trace in enumerate(word):
            for position, letter in enumerate(trace):
                action = translation_letter(letter, direction)
                if action:
                    changed, factor = action
                    replacement = trace[:position] + (changed,) + trace[position + 1:]
                    sign, key = power_sum_canonical(word[:trace_index] + (replacement,) + word[trace_index + 1:])
                    if sign:
                        result[key] += coefficient * factor * sign * (-1) ** (preceding if direction >= 2 else 0)
                preceding += odd(letter)
    return clean(result)


def raising(row, direction):
    result = Counter()
    for word, coefficient in row.items():
        for trace_index, trace in enumerate(word):
            for position, (a, b, theta) in enumerate(trace):
                if direction == 3:
                    if not b:
                        continue
                    changed, factor = (a + 1, b - 1, theta), a + 1
                else:
                    source, target = ((1, 0) if direction == 1 else (2, 1))
                    if source not in theta or target in theta:
                        continue
                    changed = (a, b, tuple(sorted(target if i == source else i for i in theta)))
                    factor = 1
                replacement = trace[:position] + (changed,) + trace[position + 1:]
                sign, key = power_sum_canonical(word[:trace_index] + (replacement,) + word[trace_index + 1:])
                if sign:
                    result[key] += coefficient * factor * sign
    return clean(result)


def multiply(left, right):
    result = Counter()
    for first, a in left.items():
        for second, b in right.items():
            sign, key = power_sum_canonical(first + second)
            if sign:
                result[key] += a * b * sign
    return clean(result)


def combine(rows, coefficients):
    result = Counter()
    for row, coefficient in zip(rows, coefficients):
        if coefficient:
            for word, value in row.items():
                result[word] += coefficient * value
    return clean(result)


def modular_insert(row, pivots, prime):
    row = {key: int(value) % prime for key, value in row.items() if int(value) % prime}
    while row:
        pivot = min(row)
        if pivot not in pivots:
            scale = pow(row[pivot], -1, prime)
            pivots[pivot] = {key: value * scale % prime for key, value in row.items()}
            return True
        factor = row[pivot]
        for key, value in pivots[pivot].items():
            value = (row.get(key, 0) - factor * value) % prime
            if value:
                row[key] = value
            else:
                row.pop(key, None)
    return False


def connected_candidates(weight, length):
    first_jets = ((1, 0, ()), (0, 1, ()), (0, 0, (0,)),
                  (0, 0, (1,)), (0, 0, (2,)))
    for plus, minus in product((0, 1), repeat=2):
        if plus > weight[0] or minus > weight[1]:
            continue
        for theta in product((0, 1), repeat=3):
            flavours = tuple(weight[2 + i] - theta[i] for i in range(3))
            if min(flavours) < 0 or plus + minus + sum(flavours) != length:
                continue
            occupations = (plus, minus) + flavours
            base = tuple(sorted(letter for letter, count in zip(first_jets, occupations) for _ in range(count)))
            steps = ([0] * (weight[0] - plus) + [1] * (weight[1] - minus)
                     + [i + 2 for i in range(3) if theta[i]])
            row = cartan({(base,): 1})
            for direction in steps:
                row = translation(row, direction)
            yield {"base_letters": base, "translations": steps}, row


def connected_basis(maximum_weight, maximum_length, prime):
    generators, sectors = [], []
    for weight in product(*(range(value + 1) for value in maximum_weight)):
        for length in range(2, min(sum(weight), maximum_length) + 1, 2):
            expected = single_trace_coefficient(weight, length)
            if not expected:
                continue
            pivots, selected, attempted = {}, [], 0
            for recipe, row in connected_candidates(weight, length):
                attempted += 1
                if modular_insert(row, pivots, prime):
                    selected.append(len(generators))
                    generators.append({"weight": weight, "length": length,
                                       "parity": (length + sum(weight[2:])) % 2,
                                       "recipe": recipe, "cartan": row})
            if len(selected) != expected:
                raise ArithmeticError({"weight": weight, "length": length,
                                       "character_dimension": expected, "generated_rank": len(selected)})
            sectors.append({"weight": weight, "length": length, "character_dimension": expected,
                            "candidate_recipes": attempted, "selected_generators": selected})
    return generators, sectors


def product_recipes(generators, weight, length, maximum_recipes):
    bounds = (length,) + tuple(weight)
    recipes = {(0, 0, 0, 0, 0, 0): [()]}
    for index, generator in enumerate(generators):
        degree = (generator["length"],) + generator["weight"]
        updated = {key: list(value) for key, value in recipes.items()}
        for current, values in recipes.items():
            maximum = min((bound - value) // increment for bound, value, increment in zip(bounds, current, degree) if increment)
            if generator["parity"]:
                maximum = min(maximum, 1)
            for count in range(1, maximum + 1):
                key = tuple(value + count * increment for value, increment in zip(current, degree))
                updated.setdefault(key, []).extend(value + (index,) * count for value in values)
        recipes = updated
        if sum(map(len, recipes.values())) > maximum_recipes:
            raise RuntimeError("The predeclared product-recipe limit was reached; no incomplete span is accepted.")
    return recipes.get(bounds, [])


@lru_cache(None)
def set_partitions(size):
    if size == 0:
        return ((),)
    result = []
    for partition in set_partitions(size - 1):
        result.append(partition + ((size - 1,),))
        for index in range(len(partition)):
            result.append(partition[:index] + (partition[index] + (size - 1,),) + partition[index + 1:])
    return tuple(result)


@lru_cache(maxsize=65536)
def finite_word(word, rank):
    result = Counter()
    parities = [sum(odd(letter) for letter in trace) % 2 for trace in word]
    for partition in set_partitions(len(word)):
        if len(partition) > rank:
            continue
        order = [index for block in partition for index in block]
        factor = (-1) ** sum(first > second and parities[first] and parities[second]
                            for i, first in enumerate(order) for second in order[i + 1:])
        blocks = []
        for block in partition:
            letters = tuple(letter for index in block for letter in word[index])
            sign, monomial = cartan_trace(letters)
            if not sign:
                factor = 0
                break
            factor *= sign // 2
            blocks.append(monomial)
        if not factor:
            continue
        sign, canonical = power_sum_canonical(tuple(blocks))
        if sign:
            # Coefficient of the canonical coloured monomial, not an orbit
            # average. Equal even blocks contribute every permutation.
            factor *= sign * math.prod(math.factorial(count) for count in Counter(canonical).values())
            result[canonical] += factor
    return tuple(clean(result).items())


def finite_colour(row, rank):
    result = Counter()
    for word, coefficient in row.items():
        for orbit, factor in finite_word(word, rank):
            result[orbit] += coefficient * factor
    return clean(result)


def encode_word(word):
    return [[[a, b, list(theta)] for a, b, theta in trace] for trace in word]


def decode_word(word):
    return tuple(tuple((a, b, tuple(theta)) for a, b, theta in trace) for trace in word)


def encode_poly(row):
    return [[int(value), encode_word(word)] for word, value in sorted(row.items())]


def decode_poly(row):
    return {decode_word(word): int(value) for value, word in row}


def construct(rank, weight, length, prime=1000003, maximum_recipes=1000000):
    weight = tuple(weight)
    if rank < 3 or length < 2 or length % 2:
        raise ValueError("This stable Sp constructor requires rank>=3 and positive even Y.")
    generators, sectors = connected_basis(weight, length, prime)
    recipes = product_recipes(generators, weight, length, maximum_recipes)
    character, _ = stable_weight_character(weight, length)
    expected_weight = character.get((length,) + weight, 0)
    if len(recipes) != expected_weight:
        raise ArithmeticError(("product character", len(recipes), expected_weight))
    rows = []
    for recipe in recipes:
        row = {(): 1}
        for index in recipe:
            row = multiply(row, generators[index]["cartan"])
        rows.append(row)
    pivots = {}
    for row in rows:
        if not modular_insert(row, pivots, prime):
            raise ArithmeticError("Stable power-sum products lost a declared independent direction.")
    images = [{(axis, key): coefficient for axis in (1, 2, 3)
               for key, coefficient in raising(row, axis).items()} for row in rows]
    coordinates = sorted({key for image in images for key in image})
    lookup = {key: index for index, key in enumerate(coordinates)}
    matrix = fmpz_mat(len(coordinates), len(rows))
    for column, row in enumerate(images):
        for key, coefficient in row.items():
            matrix[lookup[key], column] = coefficient
    kernel, dimension = matrix.nullspace()
    expected_highest = stable_highest_weight(weight, [length])["dimensions"][str(length)]
    if dimension != expected_highest:
        raise ArithmeticError(("complete even raising kernel", dimension, expected_highest))
    combinations, highest = [], []
    for column in range(dimension):
        coefficients = [int(kernel[index, column]) for index in range(len(rows))]
        divisor = math.gcd(*coefficients)
        if next(value for value in coefficients if value) < 0:
            divisor = -divisor
        coefficients = [value // divisor for value in coefficients]
        if not (matrix * fmpz_mat([[value] for value in coefficients])).is_zero():
            raise ArithmeticError("Highest-weight coefficient kernel failed exact replay.")
        polynomial = combine(rows, coefficients)
        if any(raising(polynomial, axis) for axis in (1, 2, 3)):
            raise ArithmeticError("A complete symbolic raising equation failed.")
        combinations.append(coefficients)
        highest.append(polynomial)
    finite = [finite_colour(row, rank) for row in highest]
    all_coordinates = sorted({key for row in finite for key in row})
    dense = [[row.get(key, 0) for key in all_coordinates] for row in finite]
    exact_rank = int(fmpz_mat(dense).rank()) if dense else 0
    reduced, modular_rank = nmod_mat(dense, prime).rref() if dense else (None, 0)
    if modular_rank != exact_rank:
        raise ArithmeticError("The fixed control prime drops the exact finite Cartan rank.")
    selected_columns = []
    cursor = 0
    for i in range(modular_rank):
        while not reduced[i, cursor]:
            cursor += 1
        selected_columns.append(cursor)
        cursor += 1
    transpose = nmod_mat([[dense[row][column] for row in range(len(dense))]
                         for column in selected_columns], prime)
    reduced, selected_count = transpose.rref()
    selected_rows, cursor = [], 0
    for i in range(selected_count):
        while not reduced[i, cursor]:
            cursor += 1
        selected_rows.append(cursor)
        cursor += 1
    minor = [[dense[i][j] for j in selected_columns] for i in selected_rows]
    determinant = int(fmpz_mat(minor).det()) if minor else 1
    if not determinant % prime or selected_count != exact_rank:
        raise ArithmeticError("Finite Cartan minor failed.")
    used = sorted({index for recipe in recipes for index in recipe})
    return {"schema": "complete-stable-cycles-finite-Cartan-v1", "rank": rank,
            "weight": weight, "length": length, "prime": prime,
            "stable_weight_dimension": expected_weight, "stable_highest_dimension": expected_highest,
            "finite_Cartan_rank": exact_rank,
            "connected_sectors": sectors,
            "used_connected_generators": [{"index": index, "weight": generators[index]["weight"],
                "length": generators[index]["length"],
                "recipe": {"base_letters": encode_word((generators[index]["recipe"]["base_letters"],))[0],
                           "translations": generators[index]["recipe"]["translations"]},
                "universal_Cartan": encode_poly(generators[index]["cartan"])} for index in used],
            "product_recipes": recipes,
            "highest_combinations": [[[coefficient, index] for index, coefficient in enumerate(row) if coefficient] for row in combinations],
            "highest_universal_Cartan": [encode_poly(row) for row in highest],
            "highest_finite_Cartan": [encode_poly(row) for row in finite],
            "finite_minor": {"order": exact_rank, "rows": selected_rows,
                "coordinates": [encode_word(all_coordinates[index]) for index in selected_columns],
                "matrix": minor, "determinant_integer": str(determinant),
                "determinant_mod_prime": determinant % prime},
            "highest_weight_scope": "The stable cohomology classes are highest weight: their complete Cartan raising residuals vanish and stable Cartan restriction is injective. Raw native cochain raising residuals are not asserted to vanish.",
            "scope": "Exact stable cycles and a finite Cartan lower-bound certificate. Finite cohomology faithfulness follows only when a separately certified complete finite-cohomology upper bound equals this lower bound.",
            "score_claim": 0}


def run(registration, output):
    registration = Path(registration)
    control = json.loads(registration.read_text())
    if control["schema"] != "known-sector-finite-Cartan-registration-v1":
        raise ValueError("Wrong prospective control registration.")
    cap = control["resources"]
    resource.setrlimit(resource.RLIMIT_CPU, (cap["CPU_seconds"], cap["CPU_seconds"] + 1))
    resource.setrlimit(resource.RLIMIT_AS, (cap["address_space_bytes"], cap["address_space_bytes"]))
    wall, cpu = time.monotonic_ns(), time.process_time_ns()
    target = control["target"]
    result = construct(target["rank"], target["weight"], target["length"], control["prime"], cap["maximum_product_recipes"])
    result["resources"] = {"wall_ns": time.monotonic_ns() - wall,
                           "CPU_ns": time.process_time_ns() - cpu,
                           "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024}
    result["registration_sha256"] = digest(registration)
    result["comparison_to_published_control"] = {key: result[key] == value for key, value in control["expected"].items()}
    result["passed"] = all(result["comparison_to_published_control"].values())
    result["source_files"] = [{"path": str(path.relative_to(ROOT)), "sha256": digest(path)} for path in
        [Path(__file__).resolve(), HERE / "quantum_inventory.py", HERE / "universal_cartan.py", registration.resolve(),
         ROOT / "algorithms/sp4_discovery_20261204/translation_controls.py"]]
    Path(output).write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": result["passed"], "stable_weight_dimension": result["stable_weight_dimension"],
                      "stable_highest_dimension": result["stable_highest_dimension"],
                      "finite_Cartan_rank": result["finite_Cartan_rank"], "resources": result["resources"]}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registration", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.registration, args.out)
