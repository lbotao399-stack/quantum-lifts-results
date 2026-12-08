#!/usr/bin/env python3
"""Exact native quantum channels and stable/terminal character inventories.

No candidate, finite-rank relation, differential rank, or target answer is an
input. Stable cohomology uses Chang--Yin (1305.6314), (4.5)--(4.7), then the
native Sp graded-reversal projection and the supercommutative product. The
terminal helper is only the signed-permutation Cartan character; it does not
assert injectivity of a finite matrix cohomology into that Cartan ring.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import importlib.util
from itertools import permutations, product
import json
import math
from pathlib import Path
import resource
import sys
import time


ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def module_from_path(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def quantum_channels(rank):
    """The existing symplectic-parent charge ansatz; not class existence."""
    if rank < 3:
        raise ValueError("This inventory is restricted to the declared N>=3 family.")
    parent = (1, 1, 2 * rank - 1, 2, 2)
    length = 2 * rank + 3
    corrections, residuals = [], []
    for order in (0, 1, 2):
        weight = (1 + order, 1 + order, 2 * rank - 1 - order,
                  2 - order, 2 - order)
        corrections.append({"order": order, "weight": weight,
                            "length": length - order})
        if order:
            residuals.append({"order": order, "weight": weight,
                              "length": length + 1 - order})
    return {
        "rank": rank,
        "native_weight_order": ["n_plus", "n_minus", "theta_1", "theta_2", "theta_3"],
        "parent": {"weight": parent, "length": length},
        "corrections": corrections,
        "outgoing_residuals": residuals,
        "incoming_sources": [{"order": 1, "weight": (0, 0, 2 * rank, 3, 3),
                              "length": length}],
        "exhaustiveness": {
            "outgoing_orders_at_least_three": "theta_2=theta_3=2-r<0",
            "incoming_orders_at_least_two": "n_plus=n_minus=1-r<0"
        },
        "scope": "Complete allowed charges only; no basis, class existence, quantum action, or survival assertion."
    }


def single_trace_coefficient(weight, length):
    """Coefficient of the complete single-trace character, CY equation 4.6.

    The first two terms are combined exactly, (1+u)-u=1. Each remaining
    coefficient is counted as an integer; no truncation of jet degrees occurs
    within the requested multidegree. The length-one trace is not used by Sp.
    """
    if length <= 0 or min(weight) < 0:
        return 0
    a, b, u, v, w = weight
    answer = 0
    for k_plus in range(min(a, 1) + 1):
        for k_minus in range(min(b, 1) + 1):
            for q_v, q_w in product((0, 1), repeat=2):
                if v >= q_v and w >= q_w:
                    answer += int(k_plus + k_minus + u + v - q_v + w - q_w == length)
            if u == 0 and v >= 1:
                for q_w in (0, 1):
                    if w >= q_w:
                        answer -= int(k_plus + k_minus + v - 1 + w - q_w == length)
            if u == v == 0 and w >= 1:
                answer -= int(k_plus + k_minus + w - 1 == length)
    if length == 1 and u == v == w == 0 and a >= 1 and b >= 1:
        answer -= 1
    if answer < 0:
        raise ArithmeticError((weight, length, answer))
    return answer


def stable_weight_character(maximum_weight, maximum_length):
    """Exact Sp stable multitrace cohomology coefficients in one finite box.

    Reversal removes each odd-length connected cohomology generator. The
    bosonic factor of multiplicity m contributes binomial(m+n-1,n); the
    fermionic factor contributes binomial(m,n). Native parity is read from
    the unchanged total theta degree and letter count.
    """
    maximum_weight = tuple(maximum_weight)
    if len(maximum_weight) != 5 or min(maximum_weight) < 0 or maximum_length < 0:
        raise ValueError("Expected five nonnegative native weights and nonnegative Y.")
    bounds = (maximum_length,) + maximum_weight
    generators = []
    for weight in product(*(range(value + 1) for value in maximum_weight)):
        for length in range(2, min(maximum_length, sum(weight)) + 1, 2):
            multiplicity = single_trace_coefficient(weight, length)
            if multiplicity:
                generators.append(((length,) + weight, multiplicity,
                                   (length + sum(weight[2:])) % 2))
    answer = {(0, 0, 0, 0, 0, 0): 1}
    for degree, multiplicity, odd in sorted(generators):
        changed = dict(answer)
        for old, coefficient in answer.items():
            maximum = min((bound - value) // increment
                          for bound, value, increment in zip(bounds, old, degree)
                          if increment)
            if odd:
                maximum = min(maximum, multiplicity)
            for count in range(1, maximum + 1):
                destination = tuple(value + count * increment for value, increment in zip(old, degree))
                factor = math.comb(multiplicity, count) if odd else math.comb(multiplicity + count - 1, count)
                changed[destination] = changed.get(destination, 0) + coefficient * factor
        answer = changed
    return answer, len(generators)


def raising_differences(weight):
    if len(weight) != 5 or min(weight) < 0:
        raise ValueError("Expected five nonnegative native weights.")
    if weight[0] < weight[1] or not weight[2] >= weight[3] >= weight[4]:
        raise ValueError("Highest-weight extraction requires the existing dominant convention.")
    result = Counter()
    for spin, spin_sign in ((0, 1), (1, -1)):
        for perm in permutations(range(3)):
            shifted = (weight[0] + spin, weight[1] - spin) + tuple(
                weight[2 + j] + perm[j] - j for j in range(3))
            if min(shifted) < 0:
                continue
            sign = spin_sign * (-1) ** sum(x > y for k, x in enumerate(perm) for y in perm[k + 1:])
            result[shifted] += sign
    return {key: value for key, value in result.items() if value}


def stable_highest_weight(weight, lengths):
    weight = tuple(weight)
    lengths = tuple(sorted(set(lengths)))
    if not lengths or min(lengths) < 0:
        raise ValueError("At least one nonnegative letter length is required.")
    differences = raising_differences(weight)
    maximum_weight = tuple(max(value[k] for value in differences) for k in range(5))
    even_lengths = [length for length in lengths if length % 2 == 0]
    if even_lengths:
        character, generators = stable_weight_character(maximum_weight, max(even_lengths))
    else:
        character, generators = {}, 0
    dimensions, terms = {}, {}
    for length in lengths:
        summands = [{"weight": shifted, "sign": sign,
                     "weight_multiplicity": character.get((length,) + shifted, 0)}
                    for shifted, sign in sorted(differences.items())]
        value = sum(row["sign"] * row["weight_multiplicity"] for row in summands)
        if value < 0:
            raise ArithmeticError((weight, length, value))
        dimensions[str(length)] = value
        terms[str(length)] = summands
    return {
        "weight": weight, "dimensions": dimensions, "Weyl_difference_terms": terms,
        "generator_multidegrees": generators,
        "method": "CY 4.6; native graded-reversal even-Y projection; exact supercommutative binomial product; full even Weyl differences.",
        "scope": "Universal Sp trace complex before rank-dependent identities. Not finite Sp cohomology or a Cartan-injectivity assertion."
    }


def terminal_cartan(rank, coordinate_diagram):
    """Signed-permutation Cartan character for a full all-linear component."""
    diagram = tuple(coordinate_diagram)
    if rank < 3 or not diagram or any(x <= 0 for x in diagram) or tuple(sorted(diagram, reverse=True)) != diagram:
        raise ValueError("Expected rank>=3 and a nonempty coordinate Young diagram.")
    source = ROOT / "algorithms/sp4_discovery_20261204/terminal_cartan_characters.py"
    characters = module_from_path("native_terminal_cartan_characters", source)
    degree = sum(diagram)
    ordinary = characters.transpose(diagram)
    table = []
    if degree % 2 == 0:
        for half_blocks in characters.partitions(degree // 2):
            blocks = tuple(2 * value for value in half_blocks)
            expansion, dimension = characters.orbit_character(blocks)
            multiplicity = sum(coefficient * characters.character(ordinary, cycles)
                               for cycles, coefficient in expansion.items())
            if multiplicity.denominator != 1 or multiplicity < 0:
                raise ArithmeticError((diagram, blocks, multiplicity))
            table.append({"trace_lengths": blocks, "block_count": len(blocks),
                          "orbit_dimension": dimension, "multiplicity": multiplicity.numerator})
    values = {cycles: characters.character(ordinary, cycles) for cycles in characters.partitions(degree)}
    norm = sum(Fraction(value * value, characters.centralizer(cycles)) for cycles, value in values.items())
    if norm != 1 or values[(1,) * degree] != characters.hook_dimension(ordinary):
        raise ArithmeticError("The independent character dimension/norm identities failed.")
    stable = sum(row["multiplicity"] for row in table)
    finite = sum(row["multiplicity"] for row in table if row["block_count"] <= rank)
    return {
        "rank": rank, "coordinate_degree": degree, "coordinate_diagram": diagram,
        "ordinary_polarized_diagram": ordinary, "stable_Cartan_multiplicity": stable,
        "finite_Cartan_multiplicity": finite, "Cartan_specialization_kernel": stable - finite,
        "Specht_dimension": values[(1,) * degree], "character_norm": str(norm),
        "complete_even_block_types": table,
        "source": {"path": str(source.relative_to(ROOT)), "sha256": digest(source)},
        "scope": "All-linear-letter signed-permutation Cartan invariants. Relating this ring to finite matrix cohomology requires a separate proved theorem or exact full map certificate."
    }


def reversal_controls():
    """Check the native involution on every declared ordered connected word."""
    runtime = ROOT / "algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync"
    sys.path.insert(0, str(runtime))
    import sp_environment
    from fortuity.full import words as fw
    from fortuity.full.letters import is_ferm
    alphabet = []
    for a, b in product(range(3), repeat=2):
        for theta in product((0, 1), repeat=3):
            if 1 <= a + b + sum(theta) <= 2:
                alphabet.append((a, b, tuple(k for k, bit in enumerate(theta) if bit)))

    def add(target, source, coefficient):
        for word, value in source.items():
            target[word] += coefficient * value

    def clean(row):
        return {word: value for word, value in row.items() if value}

    def reverse(row):
        out = Counter()
        for multi, coefficient in row.items():
            if len(multi) != 1:
                raise ArithmeticError("Connected trace expected.")
            trace = multi[0]
            fermions = sum(is_ferm(letter) for letter in trace)
            sign, canonical = fw.canon_word(trace[::-1])
            if sign:
                out[(canonical,)] += coefficient * sign * (-1) ** (len(trace) + fermions * (fermions - 1) // 2)
        return clean(out)

    def q(row):
        out = Counter()
        for word, coefficient in row.items():
            add(out, fw.Q_multi(word), coefficient)
        return clean(out)

    inputs = nonzero = 0
    for length in (2, 3):
        for trace in product(alphabet, repeat=length):
            sign, canonical = fw.canon_word(trace)
            row = {(canonical,): sign} if sign else {}
            if reverse(reverse(row)) != row:
                raise ArithmeticError(("involution", trace))
            if q(reverse(row)) != reverse(q(row)):
                raise ArithmeticError(("chain map", trace))
            if sp_environment.canonical(reverse(row)) != sp_environment.canonical(row):
                raise ArithmeticError(("native quotient", trace))
            inputs += 1
            nonzero += bool(row)
    return {"passed": True, "alphabet_size": len(alphabet), "ordered_inputs": inputs,
            "nonzero_cyclic_inputs": nonzero,
            "equations": ["reversal squared equals identity", "Q0 commutes with reversal", "native Sp quotient is reversal invariant"]}


def controls(registration):
    registration = Path(registration)
    declared = json.loads(registration.read_text())
    if declared["schema"] != "native-quantum-inventory-control-registration-v1":
        raise ValueError("Wrong prospective control registration.")
    caps = declared["resource_limits"]
    resource.setrlimit(resource.RLIMIT_CPU, (caps["CPU_seconds"], caps["CPU_seconds"] + 1))
    resource.setrlimit(resource.RLIMIT_AS, (caps["address_space_bytes"], caps["address_space_bytes"]))
    wall_start, cpu_start = time.monotonic_ns(), time.process_time_ns()
    channel_results = [quantum_channels(rank) for rank in declared["charge_controls"]]
    stable = []
    for control in declared["stable_cohomology_controls"]:
        result = stable_highest_weight(control["weight"], [control["length"]])
        actual = result["dimensions"][str(control["length"])]
        if actual != control["expected"]:
            raise ArithmeticError({"control": control, "actual": actual})
        stable.append({"name": control["name"], "passed": True, **result})
    terminal = []
    for control in declared["terminal_Cartan_controls"]:
        result = terminal_cartan(control["rank"], control["coordinate_diagram"])
        for expected, actual in (("expected_stable", "stable_Cartan_multiplicity"),
                                 ("expected_finite", "finite_Cartan_multiplicity"),
                                 ("expected_kernel", "Cartan_specialization_kernel")):
            if control[expected] != result[actual]:
                raise ArithmeticError({"control": control, "result": result})
        terminal.append({"passed": True, **result})
    reversal = reversal_controls()
    paths = {Path(__file__).resolve(), registration.resolve()}
    for module in tuple(sys.modules.values()):
        file = getattr(module, "__file__", None)
        if file:
            path = Path(file).resolve()
            if path.is_relative_to(ROOT) and path.suffix == ".py":
                paths.add(path)
    return {"passed": True, "registration_sha256": digest(registration),
            "quantum_channels": channel_results, "stable_controls": stable,
            "terminal_Cartan_controls": terminal, "literal_reversal": reversal,
            "resources": {"wall_ns": time.monotonic_ns() - wall_start,
                          "CPU_ns": time.process_time_ns() - cpu_start,
                          "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024},
            "source_files": [{"path": str(path.relative_to(ROOT)), "sha256": digest(path)} for path in sorted(paths)],
            "score_claim": 0,
            "scope": "Only the frozen published controls were computed. No new target, finite-rank cohomology, quantum survival, or performance threshold claim."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    channel = sub.add_parser("channels")
    channel.add_argument("--rank", type=int, required=True)
    stable = sub.add_parser("stable")
    stable.add_argument("--weight", type=int, nargs=5, required=True)
    stable.add_argument("--lengths", type=int, nargs="+", required=True)
    terminal = sub.add_parser("terminal-cartan")
    terminal.add_argument("--rank", type=int, required=True)
    terminal.add_argument("--diagram", type=int, nargs="+", required=True)
    control = sub.add_parser("controls")
    control.add_argument("--registration", type=Path, required=True)
    for child in (channel, stable, terminal, control):
        child.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "channels":
        result = quantum_channels(args.rank)
    elif args.command == "stable":
        result = stable_highest_weight(args.weight, args.lengths)
    elif args.command == "terminal-cartan":
        result = terminal_cartan(args.rank, args.diagram)
    else:
        result = controls(args.registration)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"output": str(args.out), "passed": result.get("passed"),
                      "dimensions": result.get("dimensions"), "scope": result.get("scope")}, sort_keys=True))


if __name__ == "__main__":
    main()
