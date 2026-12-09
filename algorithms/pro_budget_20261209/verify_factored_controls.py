"""Compare complete factorization with literal joint equations on old examples."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import argparse
import hashlib
import json
import resource
import time

import factored_native_primitive
import full_native_primitive
from verify_old_controls_v2 import encoded_row, matrix, verify_linear

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def record(answer):
    result = {key: answer[key] for key in ("status", "rank", "source_columns", "homogeneous_dimension")}
    result["homogeneous_coefficients"] = [encoded_row(row) for row in answer["homogeneous_coefficients"]]
    if answer["status"] == "solved":
        result["particular_coefficients"] = encoded_row(answer["particular_coefficients"])
    else:
        result["separating_functional"] = encoded_row(answer["separating_functional"])
        result["separating_value"] = str(answer["separating_value"])
    return result


def run(registration_path):
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    registration = json.loads(Path(registration_path).read_text())
    for relative, expected in registration["source_sha256"].items():
        if digest(ROOT / relative) != expected:
            raise ValueError("Frozen source changed: " + relative)
    historical_path = HERE / "historical_preimage_control_registration.json"
    if digest(historical_path) != registration["historical_registration_sha256"]:
        raise ValueError("The old control domain changed.")
    historical = json.loads(historical_path.read_text())
    native = full_native_primitive.native_definitions()
    from sp3_verify import q_literal, raising_literal
    alphabet = [(a, b, tuple(theta)) for a, b, theta in historical["native_controls"]["alphabet"]]
    cases = []
    for length in historical["native_controls"]["ordered_trace_lengths"]:
        for letters in product(alphabet, repeat=length):
            sign, source = native.canonical((letters,))
            if not sign:
                continue
            target = dict(native.differential(source))
            if not target:
                continue
            weight = (sum(letter[0] for letter in letters), sum(letter[1] for letter in letters)) + tuple(
                sum(index in letter[2] for letter in letters) for index in range(3))
            reference = full_native_primitive.solve(target, weight, length, native=native,
                                                    **registration["reference_guards"])
            factored = factored_native_primitive.solve(target, weight, length, native=native,
                                                       **registration["factored_guards"])
            assert reference["source_words"] == factored["source_words"]
            assert all(reference[key] == factored[key]
                       for key in ("status", "rank", "source_columns", "homogeneous_dimension"))
            words = reference["source_words"]
            columns = []
            for word in words:
                column = {(0, changed): value for changed, value in q_literal({word: 1}).items()}
                for direction in (1, 2, 3):
                    column.update({(direction, changed): value
                                   for changed, value in raising_literal({word: 1}, direction).items()})
                columns.append(column)
            joint_target = {(0, word): value for word, value in target.items()}
            first, second = verify_linear(columns, joint_target, reference), verify_linear(columns, joint_target, factored)
            joined = reference["homogeneous_coefficients"] + factored["homogeneous_coefficients"]
            assert matrix(joined, list(range(len(words)))).rref()[1] == reference["homogeneous_dimension"]
            if reference["status"] == "solved":
                difference = dict(reference["particular_coefficients"])
                for index, value in factored["particular_coefficients"].items():
                    difference[index] = difference.get(index, 0) - value
                assert matrix(reference["homogeneous_coefficients"] + [difference],
                              list(range(len(words)))).rref()[1] == reference["homogeneous_dimension"]
            for polynomial in factored["complete_raising_kernel"]:
                assert all(not raising_literal(polynomial, direction) for direction in (1, 2, 3))
            cases.append({"weight": weight, "length": length, "old_source": source,
                "source_words": words, "literal_target": encoded_row(target),
                "reference": record(reference), "factored": record(factored),
                "complete_raising_kernel": [encoded_row(row) for row in factored["complete_raising_kernel"]],
                "complete_highest_character_dimension": factored["complete_highest_character_dimension"],
                "full_raising_rank": factored["full_raising_rank"],
                "same_complete_affine_solution_space": True,
                "independent_reference": first, "independent_factored": second})
            if len(cases) == 12:
                break
        if len(cases) == 12:
            break
    assert len(cases) == 12
    return {"schema": "complete-factored-native-old-control-review-v1", "passed": True,
        "registration_sha256": digest(registration_path), "cases": cases,
        "source_sha256": registration["source_sha256"],
        "wall_ns": time.monotonic_ns() - started, "CPU_ns": time.process_time_ns() - cpu,
        "process_peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
        "scope": "Same complete formal affine solution space on twelve previously published native examples.",
        "finite_colour_quotient_claim": False, "quantum_lift_claim": False,
        "new_unknown_window_disclosed": False, "score_claim": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registration", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise FileExistsError("Preserve the earlier result and choose a fresh output path.")
    try:
        result = run(args.registration)
    except Exception as error:
        result = {"passed": False, "error_type": type(error).__name__, "error": str(error),
                  "registration_sha256": digest(args.registration), "score_claim": 0}
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
        raise
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "cases": len(result["cases"]), "wall_ns": result["wall_ns"]}))
