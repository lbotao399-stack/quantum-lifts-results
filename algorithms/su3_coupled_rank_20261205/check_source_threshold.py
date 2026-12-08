"""Check the exact source solution before the forty-first original SU(3) stage."""
import argparse
import json
from math import gcd, lcm
from pathlib import Path
import sys
from zipfile import ZipFile

from flint import nmod_mat

from action import PRIME
from check_projection import indices, native_digest
from colour_rank_identity import target_minor
from shared_targets import read, write


def verify(repository, actions, payload):
    package = repository / "algorithms/su3_independent_prime_20261118"
    runtime = package / "runtime/work/sp3-native.nosync"
    sys.path.insert(0, str(runtime))
    import sp_environment
    from su3_correction_profiles_v1 import Q_letter, contents, profile

    plan = read(runtime / "su3_second_correction_profiles_v1.json")
    reference = read(repository / "data/N4_SU3_j30_independent_residuals_20261118.json")
    refs = {row["target"]: row for row in reference["targets"] if row["equation"] == 2}
    record = read(payload)
    with ZipFile(repository / "data/N4_SU3_j30_original_stages_p1000033.zip") as archive:
        order = [json.loads(archive.read(k))["manifest"]["target"]
                 for k in sorted(k for k in archive.namelist() if k.startswith("second/"))]
        first_order = [json.loads(archive.read(k))["manifest"]["target"]
                       for k in sorted(k for k in archive.namelist() if k.startswith("first/"))]
    if (len(first_order) != 13 or first_order[-1] != 9 or 12 not in first_order[:-1]
            or len(order) != 37 or order[:27] != record["production_second_targets_before_threshold"]
            or order[27] != record["next_second_target"]):
        raise ValueError("The native stage order differs")
    shape = lambda sec: tuple((tuple(k), n) for k, n in sec["profile"])
    groups = record["classical_source_profiles"]
    source_shapes = {shape(plan["sources"][s]) for s in groups}
    target_shapes = {shape(t): t["index"] for t in plan["targets"]}
    possible = set()
    for word in contents(tuple(plan["mu"]), plan["source_length"]):
        if profile(word) not in source_shapes:
            continue
        for j, letter in enumerate(word):
            for _, left, right in Q_letter(letter):
                target = target_shapes.get(profile(word[:j] + word[j+1:] + (left, right)))
                if target is not None:
                    possible.add(target)
    targets = sorted(possible.intersection(order[:27]))
    if (groups != [14, 38] or sorted(possible) != record["possible_target_profiles"]
            or targets != record["prefix_targets"] or targets != [2, 16, 31]):
        raise ArithmeticError("The exhaustive classical letter incidence differs")
    coefficients = dict(record["nonzero_native_coefficients"])
    denominator = record["denominator"]
    if (len(coefficients) != len(record["nonzero_native_coefficients"]) or denominator <= 0
            or any(not v for v in coefficients.values()) or gcd(denominator, *coefficients.values()) != 1):
        raise ValueError("Malformed rational correction")
    rhs = read(Path(__file__).with_name("data") / "native-rhs/2-31.json.gz")
    offsets = indices(package, 2, "second_Q0")
    rows = {}
    frames = []
    for t in targets:
        r = refs[t]
        checked = 0
        for kind, s, target, n, width, pin in r["matrices"]:
            if kind != "second_Q0" or s not in groups:
                continue
            if t != target or width != r["coordinates"]:
                raise ValueError("Unexpected native source incidence")
            parts = []
            for path in sorted((actions / f"e2_t{t:02}_{kind}_{s:02}").glob("[0-9]*.json.gz")):
                part = read(path)
                if part["inputs"]["first"] != len(parts) or part["inputs"]["stop"] != len(parts)+len(part["rows"]):
                    raise ValueError("Noncontiguous rational action rows")
                parts.extend(part["rows"])
            if len(parts) != n or native_digest(parts, (n, width)) != pin:
                raise ArithmeticError("The substituted rational matrix differs from production")
            for i, row in enumerate(parts, offsets[s]):
                rows.setdefault(i, {})[t] = row
            checked += n
        if not checked:
            raise ValueError("Missing classical block")
        expected = rhs["numerators"] if t == 31 else [0]*r["coordinates"]
        native_den = rhs["denominator"] if t == 31 else 1
        common = lcm(native_den, *(blocks[t][0] for blocks in rows.values() if t in blocks))
        residual = [-v*(common//native_den)*denominator for v in expected]
        for i, value in coefficients.items():
            if t not in rows.get(i, {}):
                continue
            d, row = rows[i][t]
            multiple = value*(common//d)
            residual = [a+multiple*b for a,b in zip(residual, row, strict=True)]
        if any(residual):
            raise ArithmeticError(f"Nonzero rational residual on target {t}")
        frame = target_minor(package, plan, t)
        frames.append(frame)
    if (set(coefficients)-rows.keys() or len(rows) != record["variables"]
            or sum(refs[t]["coordinates"] for t in targets) != record["evaluations"]):
        raise ArithmeticError("The reported variable or evaluation range differs")
    cols = record["minor_evaluations"]
    indices_of_rows = record["minor_variables"]
    width = sum(refs[t]["coordinates"] for t in targets)
    if (len(set(indices_of_rows)) != len(cols) or len(set(cols)) != len(cols)
            or len(cols) != record["source_minor_order"] or any(not 0 <= c < width for c in cols)):
        raise ValueError("Invalid witness minor")
    matrix = []
    for i in indices_of_rows:
        combined = []
        for t in targets:
            d, v = rows[i].get(t, (1, [0]*refs[t]["coordinates"]))
            scale = pow(d, -1, PRIME)
            combined.extend((x % PRIME)*scale % PRIME for x in v)
        matrix.append([combined[c] for c in cols])
    determinant = int(nmod_mat(matrix, PRIME).det())
    if not determinant or determinant != record["source_minor_mod_1000033"]:
        raise ArithmeticError("The directly assembled classical minor differs")
    ward = read(Path(__file__).with_name("data") / "source-ward/independent.json")["direct_checks"][1]
    parents = set(ward["possible_parent_targets"])
    if (not int(ward["rational_coefficient"]) or parents - set(order[:27]) != {order[27]}
            or 31 not in parents):
        raise ArithmeticError("The Ward row does not force the next target")
    return {"first_condition_stage": len(first_order), "second_condition_stage": len(first_order)+28,
            "last_unrestricted_second_source_stage": len(first_order)+27,
            "stages_before_first_condition": len(first_order)-1, "next_target": order[27],
            "possible_targets": sorted(possible), "verified_rational_coordinates": width,
            "nonzero_primitive_coordinates": len(coefficients), "original_classical_coefficients": len(rows),
            "minor_order": len(matrix), "minor_mod_1000033": determinant,
            "injective_target_frames": frames, "ward_parents": sorted(parents),
            "ward_coefficient": ward["rational_coefficient"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repository", "actions", "payload", "out"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    result = verify(args.repository, args.actions, args.payload)
    write(args.out, result)
    print(result["second_condition_stage"], result["verified_rational_coordinates"], result["minor_mod_1000033"])
