#!/usr/bin/env python3
"""Independent exact verification of a complete ordered flavour frame.

No producer enumeration, raising operator, character or elimination routine is
imported. A direct generating-series recurrence checks the full coordinate
count. Literal scalar substitution checks every rational kernel vector.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import argparse
import gzip
import json
import resource
import time


def require(value, message):
    if not value:
        raise ArithmeticError(message)


def weight(word):
    return tuple(sum(trace[index] for trace in word) for index in range(5))


def order(trace):
    return sum(trace), trace


def coefficient(degrees):
    """Multiply each complete trace factor once, using its exact parity."""
    if any(value < 0 for value in degrees):
        return 0
    states = sorted(product(*(range(value + 1) for value in degrees)),
                    key=lambda row: (sum(row), row))
    generators = [row for row in states
                  if row[0] <= 1 and row[1] <= 1 and sum(row) > 0
                  and sum(row) % 2 == 0]
    counts = {state: 0 for state in states}
    counts[(0, 0, 0, 0, 0)] = 1
    for generator in generators:
        exterior = (generator[0] + generator[1]) % 2
        # Increasing total degree implements the full geometric series.
        # Decreasing total degree implements the one-use exterior factor.
        for state in reversed(states) if exterior else states:
            if not counts[state]:
                continue
            destination = tuple(a + b for a, b in zip(state, generator))
            if all(a <= b for a, b in zip(destination, degrees)):
                counts[destination] += counts[state]
    return counts[tuple(degrees)]


def substituted(word, factor, removed, inserted):
    changed = list(word[factor])
    changed[removed] -= 1
    changed[inserted] += 1
    sequence = list(word)
    sequence[factor] = tuple(changed)
    indices = sorted(range(len(sequence)), key=lambda i: order(sequence[i]))
    positions = {old: new for new, old in enumerate(indices)}
    odd = [i for i, trace in enumerate(sequence) if (trace[0] + trace[1]) % 2]
    if len({sequence[i] for i in odd}) != len(odd):
        return 0, ()
    inversions = sum(positions[i] > positions[j]
                     for slot, i in enumerate(odd) for j in odd[slot + 1:])
    return (-1) ** inversions, tuple(sequence[i] for i in indices)


def verify(packet, output):
    started = time.monotonic_ns()
    processor = time.process_time_ns()
    raw = packet.read_bytes()
    record = json.loads(gzip.decompress(raw))
    require(record["status"] == "complete_exact_flavour_frame", "Incomplete frame")
    degrees = tuple(record["native_weight_dotted_first"])
    require(len(set(degrees[2:])) == 1, "The weight is not scalar balanced")
    basis = [tuple(tuple(trace) for trace in word) for word in record["full_basis"]]
    require(len(set(basis)) == len(basis), "Duplicate ordered coordinate")
    for word in basis:
        require(word == tuple(sorted(word, key=order)), "Unordered trace factors")
        require(weight(word) == degrees, "Wrong complete native weight")
        for trace in word:
            require(len(trace) == 5 and min(trace) >= 0 and trace[0] <= 1
                    and trace[1] <= 1 and sum(trace) > 0 and sum(trace) % 2 == 0,
                    "Invalid ordered trace generator")
        odd = [trace for trace in word if (trace[0] + trace[1]) % 2]
        require(len(odd) == len(set(odd)), "Repeated exterior trace factor")
    shifts = [((0, 0, 0), 1), ((1, -1, 0), -1), ((0, 1, -1), -1),
              ((2, -1, -1), 1), ((1, 1, -2), 1), ((2, 0, -2), -1)]
    character = []
    for shifted, sign in shifts:
        full_weight = degrees[:2] + tuple(degrees[i + 2] + shifted[i]
                                          for i in range(3))
        value = coefficient(full_weight)
        character.append({"weight": full_weight, "sign": sign, "coefficient": value})
        print(json.dumps(character[-1]), flush=True)
    require(character[0]["coefficient"] == len(basis) == record["complete_dimension"],
            "The complete generating-series coefficient disagrees")
    dimension = sum(row["sign"] * row["coefficient"] for row in character)
    require(dimension == record["expected_flavour_singlet_dimension"],
            "The independent Weyl coefficient disagrees")
    require(dimension > 0, "No invariant frame")
    covered = []
    vectors = []
    free = []
    for block in record["blocks"]:
        indices = block["input_indices"]
        require(len(set(indices)) == len(indices) == block["input_dimension"],
                "Incorrect input block")
        pattern = tuple(tuple(row) for row in block["signature"])
        for index in indices:
            actual = tuple(sorted((sum(trace[2:]), sum(trace[:2]))
                                  for trace in basis[index]))
            require(actual == pattern, "Block signature mismatch")
        covered.extend(indices)
        require(len(block["kernel"]) == len(block["free_coordinates"])
                == block["expected_kernel_dimension"], "Incorrect block kernel size")
        for column, free_index in zip(block["kernel"], block["free_coordinates"]):
            values = {index: Fraction(value) for index, value in column}
            require(len(values) == len(column) and set(values) <= set(indices),
                    "Invalid rational kernel support")
            require(values.get(free_index) == 1, "Missing exact free-coordinate identity")
            vectors.append(values)
            free.append(free_index)
    require(sorted(covered) == list(range(len(basis))), "Incomplete or overlapping blocks")
    require(len(record["blocks"]) == record["signature_count"], "Missing block")
    require(free == record["frame_coordinates"] and len(set(free)) == len(free)
            == len(vectors) == dimension, "Incomplete invariant basis")
    for column, values in enumerate(vectors):
        require(all(values.get(index, 0) == int(row == column)
                    for row, index in enumerate(free)), "Dependent kernel columns")
    checked = 0
    for number, values in enumerate(vectors):
        for removed, inserted in ((3, 2), (4, 3)):
            residual = Counter()
            for index, value in values.items():
                word = basis[index]
                for factor, trace in enumerate(word):
                    multiplicity = trace[removed]
                    if multiplicity:
                        sign, destination = substituted(word, factor, removed, inserted)
                        if sign:
                            residual[destination] += sign * multiplicity * value
            checked += len(residual)
            require(not any(residual.values()), "A full rational raising residual is nonzero")
        if (number + 1) % 25 == 0:
            print(json.dumps({"complete_kernel_columns_checked": number + 1}), flush=True)
    result = {
        "schema": "independent-complete-ordered-flavour-frame-v1",
        "passed": True,
        "packet_sha256": sha256(raw).hexdigest(),
        "reviewer_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "native_weight_dotted_first": degrees,
        "complete_ordered_coordinates": len(basis),
        "independent_character_coefficients": character,
        "exact_flavour_singlet_dimension": dimension,
        "independent_exact_kernel_columns": len(vectors),
        "exact_rational_raising_equations_checked": checked,
        "complete_free_coordinate_identity": True,
        "producer_code_imported": False,
        "finite_specialization_used": False,
        "scope": "Complete stable ordered flavour-singlet frame; no finite relation or differential decision.",
        "processor_nanoseconds": time.process_time_ns() - processor,
        "elapsed_nanoseconds": time.monotonic_ns() - started,
        "peak_rss_kib_before_serialization": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({key: result[key] for key in ("passed", "complete_ordered_coordinates",
          "exact_flavour_singlet_dimension", "exact_rational_raising_equations_checked")}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()
    verify(arguments.packet, arguments.out)
