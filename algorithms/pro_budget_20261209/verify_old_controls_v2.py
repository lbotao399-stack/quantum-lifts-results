"""Independent full-equation checks on the prospectively fixed old controls.

The producer uses rational sparse column elimination.  This verifier uses
FLINT rational row reduction and the separately implemented literal native
differential/raising maps.  It does not import either historical projector.
"""
from __future__ import annotations

from fractions import Fraction
from itertools import product
from pathlib import Path
import argparse
import hashlib
import json
import random
import resource
import sys
import time

from flint import fmpq_mat

import complete_exact_solve
import full_native_primitive

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def matrix(columns, coordinates):
    result = fmpq_mat(len(coordinates), len(columns))
    for column_index, column in enumerate(columns):
        for row_index, coordinate in enumerate(coordinates):
            result[row_index, column_index] = str(column.get(coordinate, 0))
    return result


def verify_linear(columns, target, answer):
    coordinates = sorted(set(target).union(*(set(column) for column in columns)))
    complete = matrix(columns, coordinates)
    augmented = matrix(columns + [target], coordinates)
    image_rank, augmented_rank = complete.rref()[1], augmented.rref()[1]
    assert answer["rank"] == image_rank
    assert answer["source_columns"] == len(columns)
    homogeneous = answer["homogeneous_coefficients"]
    homogeneous_matrix = matrix(homogeneous, list(range(len(columns))))
    assert homogeneous_matrix.rref()[1] == len(homogeneous) == len(columns) - image_rank
    assert complete * homogeneous_matrix == fmpq_mat(len(coordinates), len(homogeneous))
    if image_rank == augmented_rank:
        assert answer["status"] == "solved"
        particular = matrix([answer["particular_coefficients"]], list(range(len(columns))))
        assert complete * particular == matrix([target], coordinates)
    else:
        assert answer["status"] == "inconsistent" and augmented_rank == image_rank + 1
        witness = answer["separating_functional"]
        row = matrix([witness], coordinates).transpose()
        assert row * complete == fmpq_mat(1, len(columns))
        value = row * matrix([target], coordinates)
        assert value[0, 0] != 0 and str(value[0, 0]) == str(answer["separating_value"])
    return {"full_image_rank": image_rank, "full_augmented_rank": augmented_rank,
            "full_kernel_dimension": len(homogeneous),
            "independent_rational_kernel_rank": homogeneous_matrix.rref()[1],
            "every_original_equation_checked": True}


def encoded_row(row):
    return [[key, str(value)] for key, value in sorted(row.items())]


def encoded_answer(answer):
    keys = ("status", "source_columns", "rank", "homogeneous_dimension",
            "homogeneous_distinguished_indices", "full_coordinate_count",
            "full_original_equations_checked", "complete_homogeneous_basis",
            "elimination_operations", "maximum_coefficient_bits", "stored_sparse_entries")
    result = {key: answer[key] for key in keys}
    result["homogeneous_coefficients"] = [encoded_row(row)
                                           for row in answer["homogeneous_coefficients"]]
    if answer["status"] == "solved":
        result["particular_coefficients"] = encoded_row(answer["particular_coefficients"])
    else:
        result["separating_functional"] = encoded_row(answer["separating_functional"])
        result["separating_value"] = str(answer["separating_value"])
        result["nonzero_full_residual"] = encoded_row(answer["nonzero_full_residual"])
    return result


def old_matrix_cases(registration):
    # Exact historical generator, seed and random-call order, unchanged.
    generator = random.Random(registration["matrix_controls"]["seed"])
    for case in range(registration["matrix_controls"]["random_cases"]):
        count, width = 1 + case % 12, 2 + case % 12
        columns = [{j: Fraction(generator.randint(-7, 7), generator.randint(1, 5))
                    for j in range(width - 1)} for _ in range(count)]
        if case % 3 == 0 and count > 1:
            columns[-1] = columns[0]
        if case % 2:
            target = {width - 1: Fraction(1)}
        else:
            factors = [Fraction(generator.randint(-5, 5), generator.randint(1, 4))
                       for _ in columns]
            target = {j: sum((factor * column.get(j, 0)
                              for factor, column in zip(factors, columns)), Fraction(0))
                      for j in range(width)}
        yield case, columns, target


def run(registration_path):
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    registration = json.loads(Path(registration_path).read_text())
    for relative, expected in registration["source_sha256"].items():
        if digest(ROOT / relative) != expected:
            raise ValueError("Frozen generic control source changed: " + relative)
    historical_path = HERE / "historical_preimage_control_registration.json"
    if digest(historical_path) != registration["historical_registration"]["sha256"]:
        raise ValueError("The historical control domain changed.")
    historical = json.loads(historical_path.read_text())
    matrix_results = []
    for case, columns, target in old_matrix_cases(historical):
        answer = complete_exact_solve.solve(columns, target)
        independent = verify_linear(columns, target, answer)
        matrix_results.append({"case": case, "columns": [encoded_row(row) for row in columns],
                               "target": encoded_row(target), "answer": encoded_answer(answer),
                               "independent": independent})
    native = full_native_primitive.native_definitions()
    from sp3_verify import canonical_literal, q_literal, raising_literal
    alphabet = [(a, b, tuple(theta))
                for a, b, theta in historical["native_controls"]["alphabet"]]
    native_results = []
    for length in historical["native_controls"]["ordered_trace_lengths"]:
        for letters in product(alphabet, repeat=length):
            sign, source = native.canonical((letters,))
            if not sign:
                continue
            target = dict(native.differential(source))
            if not target:
                continue
            assert q_literal({source: 1}) == target and not q_literal(target)
            weight = (sum(letter[0] for letter in letters), sum(letter[1] for letter in letters)) + tuple(
                sum(index in letter[2] for letter in letters) for index in range(3))
            answer = full_native_primitive.solve(target, weight, length, native=native,
                                                 **registration["native_guards"])
            words = answer["source_words"]
            columns = []
            for word in words:
                assert canonical_literal(word) == (1, word)
                column = {(0, key): value for key, value in q_literal({word: 1}).items()}
                for direction in (1, 2, 3):
                    column.update({(direction, key): value
                                   for key, value in raising_literal({word: 1}, direction).items()})
                assert column == full_native_primitive.joint_column(word, native)
                columns.append(column)
            joint_target = {(0, word): value for word, value in target.items()}
            independent = verify_linear(columns, joint_target, answer)
            if answer["status"] == "solved":
                particular = answer["particular_native_polynomial"]
                assert q_literal(particular) == target
                assert all(not raising_literal(particular, direction) for direction in (1, 2, 3))
            for polynomial in answer["homogeneous_native_polynomials"]:
                assert not q_literal(polynomial)
                assert all(not raising_literal(polynomial, direction) for direction in (1, 2, 3))
            native_results.append({"old_source_word": source, "weight": weight, "source_length": length,
                "source_words": words, "complete_content_characters": answer["complete_content_characters"],
                "full_joint_columns": [encoded_row(column) for column in columns],
                "literal_target": encoded_row(target), "answer": encoded_answer(answer),
                "independent": independent,
                "all_literal_differential_and_raising_maps_equal": True})
            if len(native_results) == 12:
                break
        if len(native_results) == 12:
            break
    assert len(native_results) == 12 and len(matrix_results) == 64
    failures = {}
    try:
        complete_exact_solve.solve([{0: 1.5}], {})
    except TypeError:
        failures["floating_point_rejected"] = True
    try:
        complete_exact_solve.solve([{0: 1, 1: 1}, {0: 1, 1: 2}], {}, operation_limit=1)
    except complete_exact_solve.Unresolved:
        failures["resource_exhaustion_is_unknown"] = True
    failures["empty_complete_source_and_zero_target"] = complete_exact_solve.solve([], {})["status"] == "solved"
    no_source = complete_exact_solve.solve([], {0: Fraction(1)})
    verify_linear([], {0: Fraction(1)}, no_source)
    failures["empty_complete_source_has_exact_separating_witness"] = no_source["status"] == "inconsistent"
    assert len(failures) == 4 and all(failures.values())
    sources = {str(path.resolve().relative_to(ROOT)): digest(path)
               for path in (HERE / "complete_exact_solve.py", HERE / "full_native_primitive.py",
                            Path(__file__), ROOT / "algorithms/native_solver_20261204/sp3_verify.py")}
    for module in tuple(sys.modules.values()):
        filename = getattr(module, "__file__", None)
        if filename:
            path = Path(filename).resolve()
            if path.is_relative_to(ROOT) and path.suffix == ".py":
                sources[str(path.relative_to(ROOT))] = digest(path)
    return {"schema": "complete-simultaneous-native-old-controls-v1", "passed": True,
            "registration_sha256": digest(registration_path),
            "historical_registration": registration["historical_registration"],
            "matrix_cases": matrix_results, "native_cases": native_results,
            "failure_controls": failures, "source_sha256": sources,
            "wall_ns": time.monotonic_ns() - started, "CPU_ns": time.process_time_ns() - cpu,
            "process_peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
            "independent_methods": "FLINT rational row reduction; sp3_verify.q_literal and raising_literal",
            "shared_inputs": "Native trace enumeration and stable invariant characters are shared and explicitly checked for saturation.",
            "new_unknown_window_disclosed": False, "new_finite_rank_class_claim": False,
            "Pro_budget_trial_claim": False, "score_claim": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registration", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise FileExistsError("Preserve the earlier control outcome and select a fresh output path.")
    try:
        result = run(args.registration)
    except Exception as error:
        result = {"schema": "complete-simultaneous-native-control-failure-v1", "passed": False,
                  "error_type": type(error).__name__, "error": str(error),
                  "registration_sha256": digest(args.registration), "score_claim": 0}
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
        raise
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "matrix_cases": len(result["matrix_cases"]),
                      "native_cases": len(result["native_cases"]), "wall_ns": result["wall_ns"]}))
