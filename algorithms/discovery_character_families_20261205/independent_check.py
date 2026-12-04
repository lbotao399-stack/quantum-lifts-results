#!/usr/bin/env python3
"""Independent full-window replay using literal rim strips and subset sums."""
from collections import Counter
from fractions import Fraction
from functools import cache
import argparse
import hashlib
import importlib.util
from itertools import permutations, product
import json
from pathlib import Path
import resource
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PATTERNS = ROOT/"algorithms/discovery_character_20261205/independent_check.py"
spec = importlib.util.spec_from_file_location("independent_native_patterns", PATTERNS)
native = importlib.util.module_from_spec(spec)
spec.loader.exec_module(native)
characters = native.characters


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


@cache
def invariant_trace(family, parameter, cycles):
    # Explicit subsets are different from the constructor's incremental
    # cycle polynomial. Coincident subsets are collected only afterwards.
    if family == "SU":
        choices = Counter()
        for keep in product((False, True), repeat=len(cycles)):
            chosen = tuple(cycles[index] for index in range(len(cycles)) if keep[index])
            choices[chosen] += (-1)**(len(cycles)-sum(keep))
        return sum(coefficient*sum(characters.symmetric_character(shape, selected)**2
                   for shape in characters.partitions(sum(selected)) if len(shape) <= parameter)
                   for selected, coefficient in choices.items() if coefficient)
    if family not in ("Sp", "SO"):
        raise ValueError(family)
    if family == "SO" and (parameter < 5 or not parameter % 2):
        raise ValueError("The independent proof also excludes even SO and SO3.")
    degree = sum(cycles)
    shapes = ([tuple(value for row in half for value in (row, row))
               for half in characters.partitions(degree) if len(half) <= parameter]
              if family == "Sp" else
              [tuple(2*value for value in half) for half in characters.partitions(degree)
               if len(half) <= parameter])
    choices = Counter()
    for double in product((False, True), repeat=len(cycles)):
        chosen = []
        for length, selected in zip(cycles, double):
            chosen.extend((2*length,) if selected else (length, length))
        choices[tuple(sorted(chosen, reverse=True))] += (-1)**sum(double) if family == "SO" else 1
    numerator = sum(coefficient*sum(characters.symmetric_character(shape, selected) for shape in shapes)
                    for selected, coefficient in choices.items() if coefficient)
    denominator = 2**len(cycles)
    assert numerator % denominator == 0
    return numerator//denominator


@cache
def gauge_multiplicity(family, parameter, bosons, fermions):
    terms = {(): Fraction(1)}
    for odd, counts in ((False, bosons), (True, fermions)):
        for count in counts:
            following = Counter()
            for previous, value in terms.items():
                for cycles, coefficient in characters.species_cycles(count, odd):
                    following[tuple(sorted(previous+cycles, reverse=True))] += value*coefficient
            terms = {key: value for key, value in following.items() if value}
    answer = sum(value*invariant_trace(family, parameter, cycles) for cycles, value in terms.items())
    assert answer.denominator == 1 and answer >= 0
    return int(answer)


@cache
def dimension(family, parameter, weight, length):
    values = Counter()
    rho = (2, 1, 0)
    for dotted_shift in (0, 1):
        for order in permutations(range(3)):
            sign = (-1)**(dotted_shift+sum(order[i] > order[j] for i in range(3) for j in range(i+1, 3)))
            shifted = (weight[0]+dotted_shift, weight[1]-dotted_shift) + tuple(
                weight[i+2]+rho[i]-rho[order[i]] for i in range(3))
            for bosons, fermions, count in native.patterns(shifted, length):
                values[sum(fermions)] += sign*count*gauge_multiplicity(family, parameter, bosons, fermions)
    assert all(value >= 0 for value in values.values())
    return {str(key): value for key, value in sorted(values.items()) if value}


def run(report_path, out):
    start_wall, start_cpu = time.monotonic_ns(), time.process_time_ns()
    report = json.loads(report_path.read_text())
    registration = json.loads((HERE/"REGISTER.json").read_text())
    assert report["status"] == "complete_exact_character_screen"
    pins = {str(path.relative_to(ROOT)): digest(path) for path in
            (HERE/"independent_check.py", PATTERNS, native.CHARACTERS, HERE/"REGISTER.json", report_path)}
    for path, sha in report["source_pins"].items():
        assert digest(ROOT/path) == sha
    expected = {(group["family"], group["parameter"], tuple(dotted)+(a, b, total-a-b))
                for group in registration["groups"] for dotted in registration["dotted_weights"]
                for total in registration["flavour_totals"] for a in range(total+1)
                for b in range(total-a+1) if a >= b >= total-a-b >= 0}
    expected.update((row["family"], row["parameter"], tuple(row["weight"]))
                    for row in registration["extra_complete_columns"])
    actual = {(row["family"], row["parameter"], tuple(row["native_weight"])) for row in report["rows"]}
    assert expected == actual and len(actual) == len(report["rows"])
    rim_controls = characters.low_degree_controls()
    for row in report["scalar_exterior_controls"]:
        length = row["length"]
        count = (length,) if length else ()
        assert gauge_multiplicity(row["family"], row["parameter"], count, ()) == row["symmetric"]
        assert gauge_multiplicity(row["family"], row["parameter"], (), count) == row["exterior"]
    # A length-two cycle contributes one, not three, to the SU adjoint trace.
    assert invariant_trace("SU", 3, (2,)) == 1
    assert invariant_trace("SU", 3, (1, 1)) == 1
    checked_dimensions = checked_blocks = 0
    summaries = []
    for index, row in enumerate(report["rows"]):
        family, parameter, weight = row["family"], row["parameter"], tuple(row["native_weight"])
        assert [c["length"] for c in row["cochains"]] == list(range(sum(weight)+2))
        assert [b["length"] for b in row["blocks"]] == list(range(sum(weight)+1))
        for cochain in row["cochains"]:
            length = cochain["length"]
            stable_parameter = max(5, 2*length+1) if family == "SO" else max(3, length)
            finite = dimension(family, parameter, weight, length)
            stable = dimension(family, stable_parameter, weight, length)
            assert cochain["stable_comparison_parameter"] == stable_parameter
            assert finite == cochain["finite_by_fermion_degree"]
            assert stable == cochain["stable_by_fermion_degree"]
            relations = {str(degree): stable.get(str(degree), 0)-finite.get(str(degree), 0)
                         for degree in set(map(int, stable)) | set(map(int, finite))}
            assert all(value >= 0 for value in relations.values())
            relations = {key: value for key, value in relations.items() if value}
            assert relations == cochain["relation_by_fermion_degree"]
            assert sum(stable.values()) == cochain["stable_dimension"]
            assert sum(finite.values()) == cochain["finite_dimension"]
            assert sum(relations.values()) == cochain["relation_dimension"]
            checked_dimensions += 2
        for block in row["blocks"]:
            source, outgoing = row["cochains"][block["length"]:block["length"]+2]
            upper = min(source["finite_dimension"], outgoing["relation_dimension"])
            assert block["fortuitous_dimension_interval"] == [0, upper]
            assert block["status"] == ("exact_no_fortuity" if upper == 0 else "unresolved_requires_differentials")
            checked_blocks += 1
        if index % 12 == 0 or index >= len(report["rows"])-3:
            summaries.append(dict(completed_columns=index+1, dimension_maps_checked=checked_dimensions,
                                  quotient_bounds_checked=checked_blocks))
            print(json.dumps(summaries[-1]), flush=True)
    assert checked_blocks == report["blocks"] == 1172
    for control in registration["known_positive_controls"]:
        row = next(row for row in report["rows"] if (row["family"], row["parameter"], row["native_weight"]) ==
                   (control["family"], control["parameter"], control["weight"]))
        assert row["blocks"][control["length"]]["fortuitous_dimension_interval"][1] > 0
    for path, sha in pins.items():
        assert digest(ROOT/path) == sha
    result = dict(status="passed", complete_window_verified=True, columns=len(report["rows"]),
                  dimension_maps_checked=checked_dimensions, quotient_bounds_checked=checked_blocks,
                  scalar_exterior_controls_checked=len(report["scalar_exterior_controls"])*2,
                  rim_strip_controls=rim_controls, SU_cycle_sign_controls=2,
                  independent_algorithm="Explicit cycle subsets, literal connected Young rim strips, rational species projectors and ordered full-letter contents.",
                  source_pins=pins, wall_ns=time.monotonic_ns()-start_wall,
                  processor_ns=time.process_time_ns()-start_cpu,
                  peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  positive_new_classes_claimed=0, differential_matrices_computed=0,
                  scope="Complete character map and quotient-bound verification under the proved SU/Sp/oddSO trace-specialization hypotheses.")
    out.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", type=Path, default=HERE/"screen.json")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.report, args.out)
