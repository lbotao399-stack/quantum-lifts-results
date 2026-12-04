#!/usr/bin/env python3
"""Exact reference classifier for an already complete finite operator sector.

This is not an enumerator, a loop-truncation theorem, or a native gauge-theory
solver. The caller supplies ALL allowed coefficient slots and ALL closure rows.
Incoming columns are quantum boundaries. Reduction rows give coordinates in
classical COHOMOLOGY, not unquotiented classical operator coordinates.

Vectors are columns. Matrices are JSON row lists; every row width must match the
named basis. Entries are integers or exact integer/fraction strings; floats are
rejected. The explicit complete_sector flag records a caller assumption, not a
proof established by this program. An omitted loop or operator direction can
produce a false uniqueness result even when all matrix checks pass.

Schema fields: complete_sector=true, operator_basis, incoming_basis,
outgoing_basis, classical_basis, incoming, outgoing, reduction, target.
All four basis fields are ordered lists of distinct strings. Empty spaces use
empty basis lists and correctly shaped empty matrices (m rows of [] for an
incoming matrix with zero columns).

The solution fibre is x0 + ker([outgoing; reduction]). Its quantum-class
ambiguity is that kernel modulo im(incoming). The solver first solves the FULL
affine system, then chooses a deterministic complement to boundaries. It never
sets correction coefficients to zero before enforcing closure.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import json
from pathlib import Path
import re
from typing import Any


def _fraction(value: Any) -> Fraction:
    if isinstance(value, bool):
        raise ValueError("Boolean entries are not rational coefficients")
    if isinstance(value, (int, Fraction)):
        return Fraction(value)
    if isinstance(value, str) and re.fullmatch(r"[+-]?\d+(?:/[+-]?\d+)?", value):
        try:
            return Fraction(value)
        except (ValueError, ZeroDivisionError) as exc:
            raise ValueError(f"Invalid rational coefficient: {value!r}") from exc
    raise ValueError(f"Use an integer or exact fraction string, not {value!r}")


def _basis(problem: dict[str, Any], key: str) -> list[str]:
    value = problem.get(key)
    if not isinstance(value, list) or not all(isinstance(x, str) for x in value):
        raise ValueError(f"{key} must be a list of basis-label strings")
    if len(set(value)) != len(value):
        raise ValueError(f"{key} contains duplicate labels")
    return value


def _matrix(value: Any, rows: int, columns: int, name: str) -> list[list[Fraction]]:
    if not isinstance(value, list) or len(value) != rows:
        raise ValueError(f"{name} must have {rows} rows")
    result = []
    for row in value:
        if not isinstance(row, list) or len(row) != columns:
            raise ValueError(f"Every {name} row must have {columns} columns")
        result.append([_fraction(x) for x in row])
    return result


def _matvec(matrix: list[list[Fraction]], vector: list[Fraction]) -> list[Fraction]:
    return [sum((a * b for a, b in zip(row, vector)), Fraction(0)) for row in matrix]


def _columns(matrix: list[list[Fraction]], count: int) -> list[list[Fraction]]:
    return [[row[j] for row in matrix] for j in range(count)]


def _from_columns(columns: list[list[Fraction]], rows: int) -> list[list[Fraction]]:
    return [[column[i] for column in columns] for i in range(rows)]


def _rref(matrix: list[list[Fraction]], columns: int, track: bool = False):
    rows = [row[:] for row in matrix]
    transform = [[Fraction(i == j) for j in range(len(rows))] for i in range(len(rows))] if track else None
    pivots = []
    for column in range(columns):
        selected = next((i for i in range(len(pivots), len(rows)) if rows[i][column]), None)
        if selected is None:
            continue
        pivot_row = len(pivots)
        rows[pivot_row], rows[selected] = rows[selected], rows[pivot_row]
        if transform is not None:
            transform[pivot_row], transform[selected] = transform[selected], transform[pivot_row]
        divisor = rows[pivot_row][column]
        rows[pivot_row] = [x / divisor for x in rows[pivot_row]]
        if transform is not None:
            transform[pivot_row] = [x / divisor for x in transform[pivot_row]]
        for i in range(len(rows)):
            if i == pivot_row or not rows[i][column]:
                continue
            multiplier = rows[i][column]
            rows[i] = [x - multiplier * y for x, y in zip(rows[i], rows[pivot_row])]
            if transform is not None:
                transform[i] = [x - multiplier * y for x, y in zip(transform[i], transform[pivot_row])]
        pivots.append(column)
        if len(pivots) == len(rows):
            break
    return rows, pivots, transform


def _rank(matrix: list[list[Fraction]], columns: int) -> int:
    return len(_rref(matrix, columns)[1])


def _nullspace(matrix: list[list[Fraction]], columns: int) -> list[list[Fraction]]:
    rows, pivots, _ = _rref(matrix, columns)
    result = []
    for free in range(columns):
        if free in pivots:
            continue
        vector = [Fraction(0)] * columns
        vector[free] = Fraction(1)
        for i, pivot in enumerate(pivots):
            vector[pivot] = -rows[i][free]
        result.append(vector)
    return result


def _solve(matrix: list[list[Fraction]], rhs: list[Fraction], columns: int):
    rows, pivots, transform = _rref([row + [value] for row, value in zip(matrix, rhs)], columns + 1, True)
    for i, row in enumerate(rows):
        if not any(row[:columns]) and row[columns]:
            return None, transform[i]
    point = [Fraction(0)] * columns
    for i, pivot in enumerate(pivots):
        if pivot < columns:
            point[pivot] = rows[i][columns]
    return point, None


def _strings(value: Any) -> Any:
    if isinstance(value, Fraction):
        return str(value)
    if isinstance(value, list):
        return [_strings(x) for x in value]
    if isinstance(value, dict):
        return {key: _strings(x) for key, x in value.items()}
    return value


def _prepare(problem: dict[str, Any]):
    if not isinstance(problem, dict):
        raise ValueError("Input must be a JSON object")
    if problem.get("complete_sector") is not True:
        raise ValueError("Require complete_sector=true; finite-sector completeness must be proved externally")
    operators = _basis(problem, "operator_basis")
    incoming_labels = _basis(problem, "incoming_basis")
    outgoing_labels = _basis(problem, "outgoing_basis")
    classical_labels = _basis(problem, "classical_basis")
    m, p = len(operators), len(incoming_labels)
    incoming = _matrix(problem.get("incoming"), m, p, "incoming")
    outgoing = _matrix(problem.get("outgoing"), len(outgoing_labels), m, "outgoing")
    reduction = _matrix(problem.get("reduction"), len(classical_labels), m, "reduction")
    target = problem.get("target")
    if not isinstance(target, list) or len(target) != len(classical_labels):
        raise ValueError("target length must equal classical_basis length")
    target = [_fraction(x) for x in target]
    for j, boundary in enumerate(_columns(incoming, p)):
        if any(_matvec(outgoing, boundary)):
            raise ValueError(f"Quantum nilpotence failed: outgoing * incoming column {j} is nonzero")
        if any(_matvec(reduction, boundary)):
            raise ValueError(f"Invalid classical-class reduction: boundary column {j} has nonzero reduction")
    return m, p, incoming, outgoing, reduction, target


def classify(problem: dict[str, Any]) -> dict[str, Any]:
    """Return exact affine/class-ambiguity certificates or an infeasibility witness."""
    m, p, incoming, outgoing, reduction, target = _prepare(problem)
    combined = outgoing + reduction
    rhs = [Fraction(0)] * len(outgoing) + target
    point, witness = _solve(combined, rhs, m)
    report = {
        "schema": "finite-completion-result-v1",
        "coefficient_field": "Q",
        "arithmetic": "fractions.Fraction",
        "sector_completeness": "Caller-declared external assumption; not certified by these matrix checks",
        "basis_order": "Input operator order; left-to-right pivots; ascending free columns",
        "checks": {"outgoing_times_incoming_zero": True, "reduction_times_incoming_zero": True},
        "operator_basis": problem["operator_basis"],
    }
    if point is None:
        report.update({"status": "no_completion", "constraint_order": "outgoing rows, then reduction rows",
                       "left_null_witness": witness,
                       "witness_rhs_pairing": sum((a * b for a, b in zip(witness, rhs)), Fraction(0))})
        return _strings(report)
    boundary_pivots = _rref(incoming, p)[1]
    all_boundaries = _columns(incoming, p)
    boundary_basis = [all_boundaries[i] for i in boundary_pivots]
    kernel_basis = _nullspace(combined, m)
    full_basis = [x[:] for x in boundary_basis]
    ambiguity_basis = []
    for vector in kernel_basis:
        trial = full_basis + [vector]
        if _rank(_from_columns(trial, m), len(trial)) > len(full_basis):
            full_basis.append(vector)
            ambiguity_basis.append(vector)
    if len(full_basis) != len(kernel_basis):
        raise AssertionError("Internal dimension failure while extending the boundary basis")
    report.update({
        "status": "complete",
        "particular_completion": point,
        "fixed_completion": point,
        "fixing_convention": "Solve the full affine system with nonpivot unknowns zero, then use the displayed complement; all ambiguity and boundary coordinates zero selects fixed_completion",
        "incoming_pivot_columns": boundary_pivots,
        "boundary_basis": boundary_basis,
        "zero_reduction_cocycle_basis": kernel_basis,
        "ambiguity_basis": ambiguity_basis,
        "dimension": {"operators": m, "boundaries": len(boundary_basis),
                      "zero_reduction_cocycles": len(kernel_basis),
                      "quantum_class_ambiguity": len(ambiguity_basis)},
        "unique_quantum_class": len(ambiguity_basis) == 0,
    })
    return _strings(report)


def normal_form(problem: dict[str, Any], candidate: list[Any]) -> dict[str, Any]:
    """Remove boundary coordinates while retaining every class-ambiguity coordinate."""
    m, _, _, outgoing, reduction, target = _prepare(problem)
    if len(candidate) != m:
        raise ValueError("Candidate length differs from operator dimension")
    vector = [_fraction(x) for x in candidate]
    if any(_matvec(outgoing, vector)) or _matvec(reduction, vector) != target:
        raise ValueError("Candidate is not a closed completion with the requested classical class")
    report = classify(problem)
    if report["status"] != "complete":
        raise AssertionError("A verified candidate exists but affine system was inconsistent")
    point = [_fraction(x) for x in report["particular_completion"]]
    boundaries = [[_fraction(x) for x in column] for column in report["boundary_basis"]]
    ambiguities = [[_fraction(x) for x in column] for column in report["ambiguity_basis"]]
    columns = boundaries + ambiguities
    coordinates, witness = _solve(_from_columns(columns, m), [x - y for x, y in zip(vector, point)], len(columns))
    if witness is not None:
        raise AssertionError("Candidate difference is not spanned by the certified fibre basis")
    ambiguity_coordinates = coordinates[len(boundaries):]
    normalized = [point[i] + sum((a * column[i] for a, column in zip(ambiguity_coordinates, ambiguities)), Fraction(0)) for i in range(m)]
    return _strings({"boundary_coordinates": coordinates[:len(boundaries)],
                     "ambiguity_coordinates": ambiguity_coordinates,
                     "normal_representative": normalized})


def _problem(operators, incoming_basis, outgoing_basis, classical_basis, incoming, outgoing, reduction, target):
    return dict(complete_sector=True, operator_basis=operators, incoming_basis=incoming_basis,
                outgoing_basis=outgoing_basis, classical_basis=classical_basis,
                incoming=incoming, outgoing=outgoing, reduction=reduction, target=target)


def self_test() -> dict[str, Any]:
    """Small exact mathematical cases, not a physical-data certification."""
    checks = []

    exact = _problem(["a", "boundary"], ["primitive"], [], ["[a]"], [[0], [1]], [], [[1, 0]], [1])
    result = classify(exact)
    assert result["dimension"] == {"operators": 2, "boundaries": 1, "zero_reduction_cocycles": 1, "quantum_class_ambiguity": 0}
    assert normal_form(exact, [1, 7]) == {"boundary_coordinates": ["7"], "ambiguity_coordinates": [], "normal_representative": ["1", "0"]}
    checks.append({"name": "exact_representative_freedom", "passed": True, "result": result})

    ambiguous = _problem(["a", "boundary", "h Z"], ["primitive"], [], ["[a]"], [[0], [1], [0]], [], [[1, 0, 0]], [1])
    result = classify(ambiguous)
    assert result["ambiguity_basis"] == [["0", "0", "1"]]
    assert result["dimension"]["quantum_class_ambiguity"] == 1
    assert normal_form(ambiguous, [1, 4, "3/5"]) == {"boundary_coordinates": ["4"], "ambiguity_coordinates": ["3/5"], "normal_representative": ["1", "0", "3/5"]}
    checks.append({"name": "genuine_class_ambiguity", "passed": True, "result": result})

    torsion_one = _problem(["h T", "h Z"], [], [], [], [[], []], [], [], [])
    result = classify(torsion_one)
    assert result["dimension"]["quantum_class_ambiguity"] == 2
    checks.append({"name": "torsion_model_before_annihilation", "passed": True,
                   "assumption": "Weight-one block of Q X=h^2 T with independent closed Z; h has weight 1, T and Z weight 0, X weight 2; no source exists in this block", "result": result})
    torsion_two = _problem(["h^2 T", "h^2 Z"], ["X"], [], [], [[1], [0]], [], [], [])
    result = classify(torsion_two)
    assert result["dimension"] == {"operators": 2, "boundaries": 1, "zero_reduction_cocycles": 2, "quantum_class_ambiguity": 1}
    assert normal_form(torsion_two, [5, 3])["normal_representative"] == ["0", "3"]
    checks.append({"name": "torsion_model_annihilated_direction", "passed": True,
                   "assumption": "Weight-two block of Q X=h^2 T with independent closed Z", "result": result})

    required = _problem(["a", "h b"], [], ["h^2 c"], ["[a]"], [[], []], [[1, 1]], [[1, 0]], [1])
    result = classify(required)
    assert result["fixed_completion"] == ["1", "-1"]
    assert result["unique_quantum_class"]
    rejected = False
    try:
        normal_form(required, [1, 0])
    except ValueError:
        rejected = True
    assert rejected
    overfixed, witness = _solve([[Fraction(1), Fraction(1)], [Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]], [Fraction(0), Fraction(1), Fraction(0)], 2)
    assert overfixed is None and witness is not None
    checks.append({"name": "forced_classical_cohomology_correction", "passed": True,
                   "identity": "Q(a-h b)=h^2 c-h^2 c=0; setting b coefficient to zero creates a false obstruction", "result": result})

    obstructed = _problem(["a"], [], ["obstruction"], ["[a]"], [[]], [[1]], [[1]], [1])
    result = classify(obstructed)
    assert result["status"] == "no_completion"
    y = [_fraction(x) for x in result["left_null_witness"]]
    assert y[0] + y[1] == 0 and y[1] != 0
    checks.append({"name": "genuine_obstruction_with_exact_left_witness", "passed": True, "result": result})

    bad_cases = []
    bad_nilpotence = dict(exact, outgoing_basis=["failure"], outgoing=[[0, 1]])
    bad_reduction = dict(exact, reduction=[[1, 1]])
    bad_float = dict(exact, reduction=[[1.0, 0]])
    bad_shape = dict(exact, incoming=[[0]])
    bad_declaration = dict(exact, complete_sector=False)
    for name, problem in [("nilpotence", bad_nilpotence), ("boundary_reduction", bad_reduction), ("float", bad_float), ("shape", bad_shape), ("missing_completeness", bad_declaration), ("non_object", [])]:
        try:
            classify(problem)
        except ValueError as exc:
            bad_cases.append({"name": name, "rejected": True, "reason": str(exc)})
        else:
            raise AssertionError(f"Invalid {name} input was accepted")
    checks.append({"name": "invalid_data_rejected", "passed": True, "cases": bad_cases})
    return {"status": "passed", "scope": "Exact reference linear-algebra cases; no native gauge-theory census",
            "case_groups": len(checks), "checks": checks}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=Path)
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.self_test and args.input is not None:
        parser.error("Use either an input JSON or --self-test")
    if not args.self_test and args.input is None:
        parser.error("Provide an input JSON or --self-test")
    try:
        report = self_test() if args.self_test else classify(json.loads(args.input.read_text()))
        code = 0
    except (ValueError, KeyError, TypeError) as exc:
        report = {"status": "invalid", "error": str(exc)}
        code = 2
    text = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end="")
    return code


if __name__ == "__main__":
    raise SystemExit(main())
