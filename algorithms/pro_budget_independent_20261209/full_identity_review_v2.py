"""Independent complete symplectic identity and connecting-quotient replay.

No identity producer, row reducer, coordinate filter or Cartan producer is
imported. All port contractions and every literal polynomial are retained.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
import importlib.util
from itertools import permutations, product
import json
from pathlib import Path
import resource
import sys
import time

from flint import fmpq_mat, fmpz, fmpz_mat, nmod_mat

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_verify as literal

CHARACTER_PATH = ROOT / "algorithms/symplectic_independent_20261204/characters.py"
specification = importlib.util.spec_from_file_location("full_literal_characters", CHARACTER_PATH)
characters = importlib.util.module_from_spec(specification)
specification.loader.exec_module(characters)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    path = Path(path)
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def letter(value):
    return int(value[0]), int(value[1]), tuple(map(int, value[2]))


def word(value):
    return tuple(tuple(letter(item) for item in trace) for trace in value)


def decode(value):
    answer = {}
    for coefficient, encoded in value:
        key = word(encoded)
        require(key not in answer, "Duplicate polynomial coordinate")
        coefficient = Fraction(coefficient)
        require(coefficient != 0, "Noncanonical stored zero")
        answer[key] = coefficient
    return answer


def combine(columns, coefficients, prime=None):
    if isinstance(coefficients, list):
        coefficients = dict(enumerate(coefficients))
    result = Counter()
    for index, factor in coefficients.items():
        index, factor = int(index), Fraction(factor)
        require(0 <= index < len(columns), "Source combination index out of range")
        for key, coefficient in columns[index].items():
            result[key] += factor * coefficient
    if prime is not None:
        return {key: field(value, prime) for key, value in result.items() if field(value, prime)}
    return {key: value for key, value in result.items() if value}


def field(value, prime):
    value = Fraction(value)
    return (value.numerator % prime) * pow(value.denominator % prime, -1, prime) % prime


@lru_cache(maxsize=128)
def matchings(points):
    if not points:
        return ((),)
    first = points[0]
    return tuple(((first, points[index]),) + rest
                 for index in range(1, len(points))
                 for rest in matchings(points[1:index] + points[index + 1:]))


@lru_cache(maxsize=128)
def complete_port_cycles(length, selected, fixed):
    require(selected == tuple(sorted(set(selected))) and len(selected) % 2 == 0,
            "Invalid antisymmetric port set")
    unused = set(range(2 * length)) - set(selected)
    used = [point for edge in fixed for point in edge]
    require(set(used) == unused and len(used) == len(set(used)), "Incomplete fixed matching")
    require(all(first < second for first, second in fixed), "Unoriented fixed edge")
    result = []
    for variable in matchings(selected):
        crossings = sum(a < c < b < d or c < a < d < b
                        for index, (a, b) in enumerate(variable)
                        for c, d in variable[index + 1:])
        sign, mates = (-1) ** crossings, {}
        for first, second in variable + fixed:
            mates[first], mates[second] = second, first
        remaining, cycles = set(range(length)), []
        while remaining:
            start = incoming = 2 * min(remaining)
            cycle = []
            while True:
                vertex = incoming // 2
                require(vertex in remaining, "Port graph revisits an unclosed vertex")
                remaining.remove(vertex)
                cycle.append(vertex)
                outgoing = incoming ^ 1
                incoming = mates[outgoing]
                sign *= -1 if outgoing > incoming else 1
                if incoming == start:
                    break
            cycles.append(tuple(cycle))
        result.append((tuple(cycles), sign))
    return tuple(result)


def contraction(letters, selected, fixed, orientation=1):
    result = Counter()
    for cycles, sign in complete_port_cycles(len(letters), selected, fixed):
        order = tuple(index for cycle in cycles for index in cycle)
        sign *= orientation * (-1) ** sum(
            first > second and literal.odd(letters[first]) and literal.odd(letters[second])
            for index, first in enumerate(order) for second in order[index + 1:])
        traces = tuple(tuple(letters[index] for index in cycle) for cycle in cycles)
        canonical_sign, canonical = literal.canonical_literal(traces)
        if canonical_sign:
            result[canonical] += sign * canonical_sign
    return {key: value for key, value in result.items() if value}


def substitute(polynomial, placeholder, replacements):
    result = Counter()
    for traces, coefficient in polynomial.items():
        places = [(i, j) for i, trace in enumerate(traces) for j, value in enumerate(trace)
                  if value == placeholder]
        require(len(places) == 1, "A homogeneous placeholder must occur exactly once")
        i, j = places[0]
        for replacement, factor in replacements:
            changed = traces[:i] + (traces[i][:j] + replacement + traces[i][j + 1:],) + traces[i + 1:]
            sign, canonical = literal.canonical_literal(changed)
            if sign:
                result[canonical] += coefficient * factor * sign
    return {key: value for key, value in result.items() if value}


def reconstruct(rank, recipe):
    require(rank >= 3, "Unsupported symplectic rank")
    kind = recipe["kind"]
    if kind == "port-pfaffian":
        letters = tuple(map(letter, recipe["content"]))
        vertices = tuple(sorted(recipe["selected_vertices"]))
        require(len(vertices) == len(set(vertices)) == 2 * rank + 2,
                "Wrong finite-dimensional antisymmetrizer")
        require(all(0 <= index < len(letters) for index in vertices), "Invalid selected vertex")
        fixed = tuple(tuple(edge) for edge in recipe["remaining_matching"])
        return contraction(letters, tuple(2 * index for index in vertices), fixed)
    require(kind in {"minimal-pfaffian", "commutator-pfaffian", "trace-product-pfaffian",
                     "cubic-pfaffian", "double-commutator-pfaffian"}, "Unknown identity recipe")
    pairs = word(recipe["pair_word"])
    require(len(pairs) == rank + 1 and all(len(pair) == 2 for pair in pairs), "Wrong Pfaffian degree")
    letters = tuple(item for pair in pairs for item in pair)
    value = contraction(letters, tuple(range(0, 2 * len(letters), 2)),
                        tuple((2 * index + 1, 2 * index + 3) for index in range(0, len(letters), 2)),
                        (-1) ** len(pairs))
    if kind == "trace-product-pfaffian":
        trace, result = tuple(map(letter, recipe["trace"])), Counter()
        for traces, coefficient in value.items():
            sign, canonical = literal.canonical_literal(traces + (trace,))
            if sign:
                result[canonical] += coefficient * sign
        return {key: coefficient for key, coefficient in result.items() if coefficient}
    substitutions = recipe["substitutions"] if kind == "double-commutator-pfaffian" else (
        [recipe] if kind in {"commutator-pfaffian", "cubic-pfaffian"} else [])
    placeholders = [letter(entry["placeholder"]) for entry in substitutions]
    require(len(placeholders) == len(set(placeholders)), "Repeated placeholder")
    for entry in substitutions:
        placeholder = letter(entry["placeholder"])
        ordered = tuple(map(letter, entry["ordered"])) if kind == "cubic-pfaffian" else (
            letter(entry["left"]), letter(entry["right"]))
        require(letters.count(placeholder) == 1 and not any(item in placeholders for item in ordered),
                "Invalid adjoint substitution")
        require(literal.odd(placeholder) == sum(map(literal.odd, ordered)) % 2,
                "Adjoint substitution changes parity")
        if kind == "cubic-pfaffian":
            require(len(ordered) == 3, "Invalid cubic adjoint word")
            sign = (-1) ** sum(literal.odd(a) * literal.odd(b)
                               for index, a in enumerate(ordered) for b in ordered[index + 1:])
        else:
            sign = -(-1) ** (literal.odd(ordered[0]) * literal.odd(ordered[1]))
        value = substitute(value, placeholder, ((ordered, 1), (ordered[::-1], sign)))
    return value


def graded_sort(items, parity):
    ordered, sign = [], 1
    for item in items:
        if parity(item) and item in ordered:
            return 0, ()
        position = len(ordered)
        while position and ordered[position - 1] > item:
            if parity(item) and parity(ordered[position - 1]):
                sign = -sign
            position -= 1
        ordered.insert(position, item)
    return sign, tuple(ordered)


def cartan(polynomial):
    """Independent supercommutative reduction by adjacent interchanges."""
    result = Counter()
    for traces, coefficient in polynomial.items():
        generators = []
        for trace in traces:
            require(bool(trace), "A colour-dependent empty trace is not admitted")
            if len(trace) % 2:
                coefficient = 0
                break
            sign, generator = graded_sort(trace, literal.odd)
            coefficient *= 2 * sign
            generators.append(generator)
        if not coefficient:
            continue
        sign, normal = graded_sort(generators, lambda row: sum(map(literal.odd, row)) % 2)
        if sign:
            result[normal] += sign * coefficient
    return {key: value for key, value in result.items() if value}


def joint(polynomial):
    result = {("Q0", key): value for key, value in literal.q_literal(polynomial).items()}
    result.update({("Cartan", key): value for key, value in cartan(polynomial).items()})
    return result


@lru_cache(maxsize=256)
def complete_contents(weight, length):
    if min(weight) < 0 or length < 0 or length > sum(weight):
        return frozenset()
    alphabet = []
    for a, b in product(range(weight[0] + 1), range(weight[1] + 1)):
        for mask in range(8):
            theta = tuple(index for index in range(3) if mask & (1 << index))
            charge = (a, b) + tuple(int(index in theta) for index in range(3))
            if 0 < sum(charge) <= sum(weight) - length + 1 and all(x <= y for x, y in zip(charge, weight)):
                alphabet.append(((a, b, theta), charge))
    alphabet.sort()
    found = set()

    def visit(start, remaining, left, chosen):
        if not left:
            if not any(remaining):
                found.add(chosen)
            return
        if sum(remaining) < left:
            return
        for index in range(start, len(alphabet)):
            value, charge = alphabet[index]
            if all(x <= y for x, y in zip(charge, remaining)):
                visit(index, tuple(y - x for x, y in zip(charge, remaining)), left - 1, chosen + (value,))

    visit(0, weight, length, ())
    return frozenset(found)


def content_dimension(content, rank):
    counts = Counter(content)
    even = tuple(sorted((count for value, count in counts.items() if not literal.odd(value)), reverse=True))
    odd = tuple(sorted((count for value, count in counts.items() if literal.odd(value)), reverse=True))
    return int(characters.gauge_multiplicity(even, odd, rank))


def highest_dimension(rank, weight, length):
    total = 0
    rho = (2, 1, 0)
    for reflected in (0, 1):
        for order in permutations(range(3)):
            inversions = sum(order[i] > order[j] for i in range(3) for j in range(i + 1, 3))
            shifted = (weight[0] + reflected, weight[1] - reflected) + tuple(
                weight[i + 2] + rho[i] - rho[order[i]] for i in range(3))
            total += (-1) ** (reflected + inversions) * sum(
                content_dimension(content, rank) for content in complete_contents(shifted, length))
    require(total >= 0, "Negative independent highest character")
    return total


def check_minor(columns, certificate, prime, tagged=False):
    indices = list(map(int, certificate["pivot_columns"]))
    coordinates = [(tag, word(encoded)) for tag, encoded in certificate["keys"]] if tagged else list(
        map(word, certificate["keys"]))
    require(len(indices) == len(set(indices)) == len(coordinates) == len(set(coordinates)) == certificate["rank"],
            "Incomplete or repeated minor coordinates")
    require(all(0 <= index < len(columns) for index in indices), "Minor source out of range")
    square = nmod_mat(len(indices), len(indices),
                      [field(columns[index].get(key, 0), prime) for key in coordinates for index in indices], prime)
    determinant = int(square.det()) if indices else 1
    require(determinant != 0 and determinant == certificate["unit_minor_determinant"],
            "Independent complete-coordinate minor differs")
    return len(indices)


def coefficient_rank(recipes, columns):
    values = [dict(enumerate(row)) if isinstance(row, list) else {int(k): v for k, v in row.items()}
              for row in recipes]
    matrix = fmpq_mat(len(values), columns)
    for i, row in enumerate(values):
        for j, value in row.items():
            require(0 <= j < columns, "Kernel source coefficient out of range")
            matrix[i, j] = str(Fraction(value))
    return matrix.rref()[1]


def authenticated_historical_packet(path):
    """Only the four immutable public controls may use the older full schema."""
    expected = {
        "d7abbfc50306a5ee5f844d9faeafa305eb5e3d1825cf5783e4aa499176761a48",
        "db70d3afdc645104becb946494064ff2b000a4b548608c824e8c574d47f6d6bc",
        "cc533ad5b8f0c9d16e0526f544eef910dcdb09d392fd62b1a0a9c32a987cc443",
        "855d26219e0f1ce719f54d3a324fe426d0d5ee8a525cb5656513502e546a0d83",
    }
    return digest(path) in expected


def complete_integer_kernel(columns):
    """Recompute on all original raising coordinates, without row selection."""
    coordinates = sorted({key for column in columns for key in column})
    matrix = fmpz_mat(len(coordinates), len(columns))
    for row, key in enumerate(coordinates):
        for column, value in enumerate(columns):
            coefficient = Fraction(value.get(key, 0))
            require(coefficient.denominator == 1, "A raw raising coefficient is not integral")
            matrix[row, column] = coefficient.numerator
    kernel, count = matrix.nullspace()
    return [{index: int(kernel[index, column]) for index in range(len(columns))
             if kernel[index, column]} for column in range(count)]


def polynomial_rank(rows):
    coordinates = sorted({key for row in rows for key in row})
    matrix = fmpq_mat(len(rows), len(coordinates))
    for index, row in enumerate(rows):
        for column, key in enumerate(coordinates):
            value = row.get(key, 0)
            if value:
                matrix[index, column] = str(Fraction(value))
    return matrix.rref()[1]


def same_complete_basis(stored, reconstructed):
    """Basis normalization is immaterial; every full coordinate is retained."""
    require(len(stored) == len(reconstructed), "An exact identity basis has the wrong dimension")
    if stored == reconstructed:
        return stored
    require(polynomial_rank(stored) == len(stored)
            and polynomial_rank(stored + reconstructed) == len(stored),
            "The stored quotient basis is not the complete verified identity space")
    return stored


def read_identities(directory, checks):
    directory = Path(directory)
    receipt = load(directory / "receipt.json")
    path = directory / "identity_packet.json.gz"
    require(receipt["schema"] == "native-pfaffian-identity-saturation-v1" and receipt["complete"],
            "A complete full identity packet is required")
    historical = authenticated_historical_packet(path)
    require(receipt["leading_coordinate_mode"] is False
            and receipt.get("projection_only", False if historical else None) is False
            and receipt.get("minimum_retained_trace_count", 0 if historical else None) == 0,
            "Discarded-coordinate or unrecognized historical packet is forbidden")
    require(digest(path) == receipt["packet_sha256"], "Identity packet hash mismatch")
    packet = load(path)
    require(all(receipt[key] == value for key, value in packet["receipt"].items()), "Embedded receipt differs")
    rank, length, prime = (int(receipt[key]) for key in ("rank", "length", "prime"))
    weight = tuple(map(int, receipt["weight"]))
    require(rank >= 3 and fmpz(prime).is_prime() and len(weight) == 5 and min(weight) >= 0, "Invalid native domain")
    keys = [tuple(tuple(pair) for pair in block["skeleton"]) for block in packet["blocks"]]
    require(keys == sorted(set(keys)), "Repeated or unordered exact content type")
    blocks = dict(zip(keys, packet["blocks"]))
    require(len(packet["content_records"]) == len(packet["provenance"]), "Missing identity provenance")
    rebuilt, contents = {}, []
    for index, (record, provenance) in enumerate(zip(packet["content_records"], packet["provenance"])):
        content = tuple(map(letter, record["content"]))
        contents.append(content)
        stable, finite = content_dimension(content, max(rank, length)), content_dimension(content, rank)
        require((stable, finite) == (record["stable_dimension"], record["finite_dimension"]),
                "Independent finite-colour characters differ")
        require(record["complete"] and stable - finite == record["identity_dimension"] == record["selected_rows"],
                "Unsaturated full finite-colour identity space")
        require(provenance["content_index"] == index, "Incorrect content provenance")
        key = tuple(tuple(pair) for pair in provenance["skeleton"])
        require(key == tuple(sorted((a + b, len(theta)) for a, b, theta in content)), "Wrong content type")
        polynomials = []
        for offset, recipe in enumerate(provenance["recipes"], provenance["skeleton_offset"]):
            value = reconstruct(rank, recipe)
            require(value == decode(blocks[key]["raw_rows"][offset]), "A full port-contraction coefficient differs")
            require(all(tuple(sorted(item for trace in traces for item in trace)) == content for traces in value),
                    "An identity mixes undeclared letter contents")
            require((key, offset) not in rebuilt, "Overlapping identity provenance")
            rebuilt[key, offset] = value
            polynomials.append(value)
            checks["raw_coefficients"] += len(value)
            checks["recipe_" + recipe["kind"]] += 1
        pivots = list(map(word, record["pivot_words"]))
        require(len(polynomials) == len(pivots) == stable - finite and len(set(pivots)) == len(pivots),
                "Incomplete raw identity minor")
        square = nmod_mat(len(pivots), len(pivots),
                          [field(row.get(key, 0), prime) for row in polynomials for key in pivots], prime)
        determinant = int(square.det()) if pivots else 1
        require(determinant != 0 and determinant == record["unit_minor_determinant"], "Raw identity determinant differs")
        checks["raw_minor_entries"] += len(pivots) ** 2
    require(len(contents) == len(set(contents)) and set(contents) == complete_contents(weight, length),
            "The literal native content inventory is incomplete")
    exact, modular, originally_stored_lifts = [], [], 0
    for key in keys:
        block = blocks[key]
        rows = [rebuilt[key, index] for index in range(len(block["raw_rows"]))]
        require(block["raising_minor_coordinates"] == "complete-polynomial", "Incomplete raising coordinates")
        raising = [{(direction, coordinate): coefficient for direction in (1, 2, 3)
                    for coordinate, coefficient in literal.raising_literal(row, direction).items()} for row in rows]
        image_rank = check_minor(raising, block["raising_minor"], prime, tagged=True)
        dimension = block["complete_highest_dimension"]
        require(len(rows) - image_rank == dimension, "Raising rank and kernel dimensions disagree")
        recipes = block["exact_lift_recipes"]
        originally_stored_lifts += len(recipes)
        missing_historical_lifts = historical and dimension > 0 and not recipes and not block["exact_rows"]
        if missing_historical_lifts:
            recipes = complete_integer_kernel(raising)
            checks["historical_full_raising_kernels_reconstructed"] += 1
        require(len(recipes) == dimension and coefficient_rank(recipes, len(rows)) == dimension,
                "Exact highest kernel is not independent and complete")
        values = [combine(rows, recipe) for recipe in recipes]
        if not missing_historical_lifts:
            require(values == [decode(row) for row in block["exact_rows"]], "An exact highest lift differs")
        require(all(not combine(raising, recipe) for recipe in recipes), "An exact raising equation is nonzero")
        require(len(block["modular_kernel_recipes"]) == dimension, "Incomplete modular highest basis")
        modular_values = []
        coefficient_rows = []
        for recipe in block["modular_kernel_recipes"]:
            coefficients = dict(enumerate(recipe)) if isinstance(recipe, list) else {int(k): v for k, v in recipe.items()}
            require(not combine(raising, coefficients, prime), "A modular raising equation is nonzero")
            modular_values.append(combine(rows, coefficients, prime))
            coefficient_rows.extend(int(coefficients.get(index, 0)) % prime for index in range(len(rows)))
        require(nmod_mat(dimension, len(rows), coefficient_rows, prime).rank() == dimension,
                "Modular highest vectors are dependent")
        if "modular_highest_rows" in block:
            require(modular_values == [{k: field(v, prime) for k, v in decode(row).items()}
                                       for row in block["modular_highest_rows"]], "Stored modular highest rows differ")
        exact.extend(values)
        modular.extend(modular_values)
        checks["raising_minor_entries"] += image_rank ** 2
        checks["exact_highest_directions"] += dimension
    expected = highest_dimension(max(rank, length), weight, length) - highest_dimension(rank, weight, length)
    require(expected == len(exact) == len(modular) == receipt["complete_highest_identity_dimension"]
            and originally_stored_lifts == receipt["exact_highest_lifts"]
            and (historical or originally_stored_lifts == expected),
            "Independent complete highest character or exact lift count differs")
    require(len(rebuilt) == receipt["raw_identity_dimension"] == receipt["full_source_identity_rows_expanded"],
            "A full raw identity was not reconstructed")
    require(len(rebuilt) == sum(len(block["raw_rows"]) for block in packet["blocks"]), "Unknown raw identity row")
    if "Q0_image_minor" in receipt:
        check_minor([literal.q_literal(row) for row in modular], receipt["Q0_image_minor"], prime)
    return {"receipt": receipt, "exact": exact, "modular": modular, "path": path,
            "authenticated_historical_full_schema": historical}


def check_kernel(columns, recipes, certificate, prime, tagged=False):
    image_rank = check_minor(columns, certificate, prime, tagged)
    require(len(recipes) + image_rank == len(columns), "Full kernel has wrong dimension")
    require(coefficient_rank(recipes, len(columns)) == len(recipes), "Full kernel vectors are dependent")
    require(all(not combine(columns, recipe) for recipe in recipes), "A complete original equation is nonzero")
    return image_rank


def verify(source_directory, target_directory, quotient_directory):
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    checks = Counter()
    source, target = read_identities(source_directory, checks), read_identities(target_directory, checks)
    first, second = source["receipt"], target["receipt"]
    require(all(first[key] == second[key] for key in ("rank", "weight", "prime"))
            and second["length"] == first["length"] + 1, "Nonadjacent complete identity packets")
    path = Path(quotient_directory) / "quotient_packet.json.gz"
    saved, data = load(Path(quotient_directory) / "receipt.json"), load(path)
    require(saved["schema"] == "native-identity-cartan-fortuity-v1" and digest(path) == saved["packet_sha256"],
            "Invalid quotient packet")
    require(all(saved[key] == value for key, value in data["receipt"].items()), "Embedded quotient receipt differs")
    require(all(saved[key] == first[key] for key in ("rank", "weight", "prime"))
            and saved["source_length"] == first["length"], "Quotient changes the exact native domain")
    require(saved["source_packet_sha256"] == digest(source["path"])
            and saved["target_packet_sha256"] == digest(target["path"]), "Quotient input pins differ")
    prime = first["prime"]
    modular_boundaries = [literal.q_literal(row) for row in source["modular"]]
    modular_joint = [joint(row) for row in target["modular"]]
    boundary_lower = check_minor(modular_boundaries, saved["boundary_minor"], prime)
    joint_lower = check_minor(modular_joint, saved["joint_minor"], prime, tagged=True)
    upper = len(target["exact"]) - boundary_lower - joint_lower
    require(upper == saved["fortuitous_dimension_upper_bound"] and upper >= 0, "Incorrect complete upper bound")
    boundaries = [literal.q_literal(row) for row in source["exact"]]
    require(all(not literal.q_literal(row) and not cartan(row) for row in boundaries),
            "The full identity boundary is not in the joint kernel")
    if saved["status"] == "proved-zero":
        require(upper == saved["fortuitous_dimension"] == 0, "Unsaturated zero conclusion")
        dimension = 0
        boundary_rank, joint_rank = boundary_lower, joint_lower
    else:
        require(saved["status"] == "proved-relation-quotient", "An unresolved quotient is not accepted")
        source["exact"] = same_complete_basis(
            [decode(row) for row in data["exact_source_highest_identities"]], source["exact"])
        target["exact"] = same_complete_basis(
            [decode(row) for row in data["exact_target_highest_identities"]], target["exact"])
        boundaries = [literal.q_literal(row) for row in source["exact"]]
        require(all(not literal.q_literal(row) and not cartan(row) for row in boundaries),
                "The stored complete boundary basis is not in the joint kernel")
        full_joint = [joint(row) for row in target["exact"]]
        boundary_rank = check_kernel(boundaries, data["full_exact_boundary_kernel"],
                                     saved["exact_boundary_rank_certificate"], prime)
        joint_rank = check_kernel(full_joint, data["full_exact_joint_kernel"],
                                  saved["exact_joint_rank_certificate"], prime, tagged=True)
        dimension = len(target["exact"]) - joint_rank - boundary_rank
        representatives = [decode(row) for row in data["fortuitous_relation_representatives"]]
        require(len(representatives) == dimension == saved["fortuitous_dimension"], "Incomplete relation quotient")
        require(saved["exact_source_identity_image_rank"] == boundary_rank
                and saved["exact_joint_kernel_dimension"] == len(target["exact"]) - joint_rank,
                "Incorrect exact ranks")
        require(len(data["representative_target_combinations"]) == dimension, "Missing representative recipes")
        for value, recipe in zip(representatives, data["representative_target_combinations"]):
            require(value == combine(target["exact"], recipe) and not joint(value), "Invalid full relation cycle")
        detectors = [decode(row) for row in data["identity_boundary_separating_functionals"]]
        require(len(detectors) == dimension, "Missing complete separating functionals")
        for index, detector in enumerate(detectors):
            pair = lambda row: sum((value * row.get(key, 0) for key, value in detector.items()), Fraction(0))
            require(all(pair(row) == 0 for row in boundaries), "A detector misses an identity boundary")
            require([pair(row) for row in representatives] == [int(index == j) for j in range(dimension)],
                    "The complete quotient pairing is not the identity")
        checks["exact_boundary_columns"] += len(boundaries)
        checks["exact_joint_columns"] += len(full_joint)
        checks["exact_detector_boundary_pairings"] += len(detectors) * len(boundaries)
    inputs = [source["path"], target["path"], path]
    return {"schema": "independent-complete-identity-quotient-review-v2", "passed": True,
            "rank": first["rank"], "weight": first["weight"], "source_length": first["length"],
            "fortuitous_relation_quotient_dimension": dimension, "checks": dict(checks),
            "source_highest_identity_dimension": len(source["exact"]),
            "target_highest_identity_dimension": len(target["exact"]),
            "source_identity_image_rank": boundary_rank, "joint_target_rank": joint_rank,
            "complete_even_highest_weight_sector_all_fermion_degrees": True,
            "even_subalgebra_meaning": "SL2 dotted spin times SL3 flavour; every allowed fermion degree remains present",
            "authenticated_historical_full_schema_inputs": [str(item["path"]) for item in (source, target)
                if item["authenticated_historical_full_schema"]],
            "input_sha256": {str(item): digest(item) for item in inputs},
            "packet_sha256": {"source": digest(source["path"]), "target": digest(target["path"]),
                              "quotient": digest(path)},
            "source_files": [{"path": Path(item).relative_to(ROOT).as_posix(), "sha256": digest(item)}
                             for item in (__file__, literal.__file__, CHARACTER_PATH)],
            "reviewer_sha256": digest(__file__), "literal_kernel_sha256": digest(literal.__file__),
            "independent_character_sha256": digest(CHARACTER_PATH),
            "wall_ns": time.monotonic_ns() - started, "CPU_ns": time.process_time_ns() - cpu,
            "process_peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
            "assumption": "Published stable Cartan injectivity and exact symplectic invariant theory in their stated full domains.",
            "scope": "Complete finite identity spaces and connecting-relation quotient only; a primitive, novelty and complete quantum decision remain separate obligations.",
            "new_scientific_points": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--target", type=Path, required=True)
    parser.add_argument("--quotient", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "Preserve the previous review; choose a fresh output path")
    try:
        result = verify(args.source, args.target, args.quotient)
    except Exception as error:
        result = {"passed": False, "error_type": type(error).__name__, "error": str(error),
                  "reviewer_sha256": digest(__file__), "new_scientific_points": 0}
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
        raise
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({key: result[key] for key in ("passed", "fortuitous_relation_quotient_dimension", "wall_ns")}))
