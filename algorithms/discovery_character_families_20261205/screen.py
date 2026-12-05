#!/usr/bin/env python3
"""Generic exact full-jet fortuity screening for SU, Sp and odd SO."""
from collections import Counter
from functools import cache
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import resource
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SP_SCREEN = ROOT/"algorithms/discovery_character_20261205/screen.py"
spec = importlib.util.spec_from_file_location("frozen_full_jet_patterns", SP_SCREEN)
native_patterns = importlib.util.module_from_spec(spec)
spec.loader.exec_module(native_patterns)
spec = importlib.util.spec_from_file_location("three_family_characters", HERE/"characters.py")
characters = importlib.util.module_from_spec(spec)
spec.loader.exec_module(characters)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


@cache
def dimensions(family, parameter, weight, length):
    characters.validate_group(family, parameter)
    values = Counter()
    for bosons, fermions, count in native_patterns.highest_patterns(weight, length):
        values[sum(fermions)] += count*characters.multiplicity_parts(bosons, fermions, family, parameter)
    assert all(value >= 0 for value in values.values()), (family, parameter, weight, length, values)
    return {str(degree): value for degree, value in sorted(values.items()) if value}


def screen_weight(family, parameter, weight):
    characters.validate_group(family, parameter)
    if len(weight) != 5 or min(weight) < 0 or weight[0] < weight[1] or not weight[2] >= weight[3] >= weight[4]:
        raise ValueError("Use a complete nonnegative dominant native five-weight tuple.")
    cochains, blocks = [], []
    for length in range(sum(weight)+2):
        stable_parameter = characters.stable_parameter(family, length)
        stable = dimensions(family, stable_parameter, weight, length)
        finite = dimensions(family, parameter, weight, length)
        relations = {str(degree): stable.get(str(degree), 0)-finite.get(str(degree), 0)
                     for degree in sorted(set(map(int, stable)) | set(map(int, finite)))}
        assert all(value >= 0 for value in relations.values())
        relations = {k: v for k, v in relations.items() if v}
        cochains.append(dict(length=length, stable_comparison_parameter=stable_parameter,
                             stable_by_fermion_degree=stable, finite_by_fermion_degree=finite,
                             relation_by_fermion_degree=relations,
                             stable_dimension=sum(stable.values()), finite_dimension=sum(finite.values()),
                             relation_dimension=sum(relations.values())))
    for length in range(sum(weight)+1):
        source, outgoing = cochains[length:length+2]
        upper = min(source["finite_dimension"], outgoing["relation_dimension"])
        reason = ("empty_finite_source" if source["finite_dimension"] == 0 else
                  "injective_outgoing_specialization" if outgoing["relation_dimension"] == 0 else
                  "nonzero_bound_requires_differentials")
        blocks.append(dict(length=length, fortuitous_dimension_interval=[0, upper],
                           status="exact_no_fortuity" if upper == 0 else "unresolved_requires_differentials", reason=reason))
    return dict(family=family, parameter=parameter, native_weight=list(weight), cochains=cochains, blocks=blocks)


def tasks(registration):
    result = [(group["family"], group["parameter"], tuple(dotted)+theta)
              for total in registration["flavour_totals"]
              for theta in native_patterns.dominant_triples(total)
              for dotted in registration["dotted_weights"]
              for group in registration["groups"]]
    result.extend((task["family"], task["parameter"], tuple(task["weight"]))
                  for task in registration["extra_complete_columns"])
    assert len(result) == len(set(result))
    return result


def source_pins():
    paths = [HERE/"screen.py", HERE/"characters.py", HERE/"REGISTER.json", SP_SCREEN,
             characters.EXACT/"exact_dims.py"]
    return {str(path.relative_to(ROOT)): digest(path) for path in paths}


def run_registered(out):
    start_wall, start_cpu = time.monotonic_ns(), time.process_time_ns()
    registration = json.loads((HERE/"REGISTER.json").read_text())
    pins = source_pins()
    todo = tasks(registration)
    controls = characters.casimir_controls()
    rows = []
    for family, parameter, weight in todo:
        row = screen_weight(family, parameter, weight)
        rows.append(row)
        print(json.dumps(dict(family=family, parameter=parameter, weight=weight,
                              excluded=sum(block["status"] == "exact_no_fortuity" for block in row["blocks"]),
                              blocks=len(row["blocks"]))), flush=True)
        out.with_name(out.stem+".partial.json").write_text(json.dumps(dict(status="partial", rows=rows,
            completed_columns=len(rows), registered_columns=len(todo), source_pins=pins), indent=2)+"\n")
    positive_controls = []
    for control in registration["known_positive_controls"]:
        row = next(row for row in rows if (row["family"], row["parameter"], row["native_weight"]) ==
                   (control["family"], control["parameter"], control["weight"]))
        block = row["blocks"][control["length"]]
        assert block["status"] == "unresolved_requires_differentials"
        positive_controls.append(dict(**control, retained_interval=block["fortuitous_dimension_interval"]))
    all_blocks = [block for row in rows for block in row["blocks"]]
    by_family = {}
    for family in ("SU", "Sp", "SO"):
        family_rows = [row for row in rows if row["family"] == family]
        family_blocks = [block for row in family_rows for block in row["blocks"]]
        by_family[family] = dict(columns=len(family_rows), blocks=len(family_blocks),
                                exact_no_fortuity=sum(b["status"] == "exact_no_fortuity" for b in family_blocks),
                                nonempty_exact_no_fortuity=sum(b["reason"] == "injective_outgoing_specialization" for b in family_blocks),
                                unresolved=sum(b["status"] != "exact_no_fortuity" for b in family_blocks))
    assert pins == source_pins()
    result = dict(schema="three-family-full-jet-relation-screen-v1", status="complete_exact_character_screen",
                  registered_columns=len(todo), completed_columns=len(rows), blocks=len(all_blocks), by_family=by_family,
                  exact_no_fortuity_blocks=sum(block["status"] == "exact_no_fortuity" for block in all_blocks),
                  unresolved_blocks=sum(block["status"] != "exact_no_fortuity" for block in all_blocks),
                  known_positive_controls_retained=positive_controls, scalar_exterior_controls=controls,
                  rows=rows, source_pins=pins, wall_ns=time.monotonic_ns()-start_wall,
                  processor_ns=time.process_time_ns()-start_cpu, peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  mathematical_boundary="Only the quotient by stable cohomology is bounded; no positive class, primitive independence or quantum map is asserted.")
    out.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({k: v for k, v in result.items() if k not in ("rows", "source_pins", "scalar_exterior_controls")}), flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registered-window", action="store_true")
    parser.add_argument("--family", choices=("SU", "Sp", "SO"))
    parser.add_argument("--parameter", type=int)
    parser.add_argument("--weight", type=int, nargs=5)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.registered_window:
        run_registered(args.out)
    else:
        if args.family is None or args.parameter is None or args.weight is None:
            parser.error("Supply --registered-window or --family, --parameter and --weight.")
        args.out.write_text(json.dumps(screen_weight(args.family, args.parameter, tuple(args.weight)), indent=2)+"\n")
