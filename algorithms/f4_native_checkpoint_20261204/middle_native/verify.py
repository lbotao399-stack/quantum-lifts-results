"""Stdlib receipt audit with independently reconstructed full native action."""
import argparse
from collections import Counter
from hashlib import sha256
import gzip
from itertools import combinations
import json
from pathlib import Path
import random

HERE = Path(__file__).resolve().parent


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def pivots(rows, prime):
    basis = {}
    for original in rows:
        row = [value % prime for value in original]
        for pivot, old in basis.items():
            scale = row[pivot]
            if scale:
                row = [(a - scale * b) % prime for a, b in zip(row, old)]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is not None:
            scale = pow(row[pivot], -1, prime)
            basis[pivot] = [value * scale % prime for value in row]
    return list(basis)


def inverse(matrix, prime):
    size = len(matrix)
    rows = [[value % prime for value in row] + [int(i == j) for j in range(size)]
            for i, row in enumerate(matrix)]
    for column in range(size):
        chosen = next(i for i in range(column, size) if rows[i][column])
        rows[chosen], rows[column] = rows[column], rows[chosen]
        scale = pow(rows[column][column], -1, prime)
        rows[column] = [value * scale % prime for value in rows[column]]
        for i in range(size):
            if i != column:
                scale = rows[i][column]
                if scale:
                    rows[i] = [(a - scale * b) % prime for a, b in zip(rows[i], rows[column])]
    return [row[size:] for row in rows]


def native_directions(coefficients, sparse, prime):
    flattened = [[0] * 676 for _ in range(52)]
    for a, entries in enumerate(sparse):
        for i, j, value in entries:
            flattened[a][26 * i + j] = value
    selected = pivots(flattened, prime)
    assert len(selected) == 52
    transform = inverse([[row[i] for i in selected] for row in flattened], prime)
    first = []
    for row in coefficients[:4]:
        matrix = [[0] * 26 for _ in range(26)]
        for coefficient, entries in zip(row, sparse):
            for i, j, value in entries:
                matrix[i][j] = (matrix[i][j] + coefficient * value) % prime
        first.append(matrix)

    reconstructed = 0

    def recover(matrix):
        nonlocal reconstructed
        flat = [value % prime for row in matrix for value in row]
        restriction = [flat[i] for i in selected]
        coordinates = [sum(restriction[j] * transform[j][a] for j in range(52)) % prime
                       for a in range(52)]
        rebuilt = [0] * 676
        for coefficient, entries in zip(coordinates, sparse):
            for i, j, value in entries:
                rebuilt[26 * i + j] = (rebuilt[26 * i + j] + coefficient * value) % prime
        assert rebuilt == flat, "every native commutator matrix entry must reconstruct"
        reconstructed += 676
        return coordinates

    action = []
    for i, j in combinations(range(4), 2):
        left, right = first[i], first[j]
        commutator = [[sum(left[a][k] * right[k][b] - right[a][k] * left[k][b]
                           for k in range(26)) % prime for b in range(26)] for a in range(26)]
        action.extend(recover(commutator))
    gauge = []
    for entries in sparse:
        row = []
        for matrix in first:
            commutator = [[0] * 26 for _ in range(26)]
            for i, j, value in entries:
                for k in range(26):
                    commutator[i][k] += value * matrix[j][k]
                    commutator[k][j] -= matrix[k][i] * value
            row.extend(recover(commutator))
        gauge.append(row)
    return action, gauge, reconstructed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path, nargs="?", default=HERE / "receipt.json")
    parser.add_argument("--out", type=Path, default=HERE / "verification.json")
    args = parser.parse_args()
    registration_bytes = (HERE / "registration.json").read_bytes()
    registration = json.loads(registration_bytes)
    for name, expected in registration["files"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    plan = json.loads((HERE / "plan.json").read_text())
    result = json.loads(args.receipt.read_text())
    assert result["checkpoint_sha256"] == digest({k: v for k, v in result.items() if k != "checkpoint_sha256"})
    assert result["registration_sha256"] == sha256(registration_bytes).hexdigest()
    assert result["status"] == "complete" and result["points_claimed"] == 0 and result["complete_C04"] is False
    assert [row["specification"] for row in result["cases"]] == plan["cases"]
    assert len(result["cases"]) == plan["expected_counts"]["total_cases"] == 144
    assert result["scientific_sha256"] == digest([{k: v for k, v in row.items() if k != "cpu_seconds"} for row in result["cases"]])
    assert result["build"]["source_sha256"] == registration["files"]["opened.cpp"]
    assert result["build"]["flags"] == ["-std=c++17", "-O3", "-fPIC", "-shared"]
    sparse = json.loads(gzip.decompress((HERE / "../../f4_resume_20261204/native26.json.gz").read_bytes()))["matrices"]
    contexts = {}
    kinds = Counter()
    coordinate_count = scalar_count = middle_source_checks = middle_action_checks = 0
    euler_checks = flavour_checks = gauge_checks = reconstructed = 0
    rows = []
    for case, row in enumerate(result["cases"]):
        spec, coordinates = row["specification"], row["coordinates"]
        kind, seed, prime = spec["kind"], spec["seed"], spec["prime"]
        kinds[kind] += 1
        size = 4 if kind in ("terminal", "action") else 6
        assert len(coordinates) == size and all(len(v) == 52 for v in coordinates)
        flat = sum(coordinates, [])
        assert all(type(value) is int and 0 <= value < prime for value in flat)
        assert row["vector_sha256"] == digest(coordinates)
        assert row["complete_coordinate_comparisons"] == len(flat)
        assert row["nonzero_coordinates"] == sum(value != 0 for value in flat)
        coordinate_count += len(flat)
        if (seed, prime) not in contexts:
            rng = random.Random(seed)
            coefficients = [[rng.randrange(-3, 4) for _ in range(52)] for _ in range(20)]
            action, gauge, count = native_directions(coefficients, sparse, prime)
            reconstructed += count
            contexts[seed, prime] = coefficients, action, gauge
        coefficients, action, gauge = contexts[seed, prime]
        if kind in ("middle", "eviction"):
            source = sum(a * b for a, b in zip(flat, sum(coefficients[4:16:2], []))) % prime
            assert source == row["generic_source"]
            assert sum(a * b for a, b in zip(flat, action)) % prime == row["generic_Q0"]
            middle_source_checks += 1
            middle_action_checks += 1
        if kind in ("terminal", "action"):
            source = row["generic_source"] if kind == "terminal" else row["generic_Q0"]
            contraction = [[sum(a * b for a, b in zip(line, source_row)) % prime
                            for source_row in coefficients[:4]] for line in coordinates]
            for j, weight in enumerate((4, 4, 4, 2)):
                assert contraction[j][j] == weight * source % prime
                flavour_checks += 1
            for j in range(4):
                for i in range(4):
                    if i != j and (j == 3 or i < 3):
                        assert contraction[j][i] == 0
                        flavour_checks += 1
            assert sum(contraction[i][i] for i in range(4)) % prime == row["Euler_contraction"] == 14 * source % prime
            euler_checks += 1
            for direction in gauge:
                assert sum(a * b for a, b in zip(direction, flat)) % prime == 0
                gauge_checks += 1
        checks = row.get("literal_coordinate_checks", [])
        expected_checks = (0, 51, 156, 311) if kind in ("middle", "eviction") else (0, 51, 104, 207) if kind == "terminal" else ()
        assert [index for index, value in checks] == list(expected_checks)
        for index, value in checks:
            assert value == flat[index]
            scalar_count += 1
        rows.append({"case": case, "kind": kind, "prime": prime, "seed": seed,
                     "nonzero_coordinates": row["nonzero_coordinates"]})
    assert dict(kinds) == {kind: plan["expected_counts"][kind] for kind in ("middle", "terminal", "action", "eviction", "partial")}
    assert coordinate_count == result["complete_coordinate_comparisons"] == plan["expected_counts"]["complete_coordinate_comparisons"] == 41600
    assert scalar_count == result["literal_coordinate_checks"] == plan["expected_counts"]["literal_coordinate_checks"] == 288
    assert result["total_cpu_seconds"] < plan["total_cpu_cap_seconds"]
    assert result["peak_resident_memory_bytes"] < plan["address_space_cap_bytes"]
    assert result["resume_count"] == len(result["stages"]) - 1
    assert result["stages"][0]["first_case"] == 0 and result["stages"][-1]["completed_cases"] == 144
    for earlier, later in zip(result["stages"], result["stages"][1:]):
        assert earlier["completed_cases"] == later["first_case"]
    report = {"schema": "f4-compiled-native-opening-stdlib-verification-v1", "passed": True,
              "scientific_sha256": result["scientific_sha256"], "checkpoint_sha256": result["checkpoint_sha256"],
              "complete_coordinate_comparisons_authenticated": coordinate_count,
              "literal_coordinate_checks_authenticated": scalar_count,
              "independent_source_reconstructions": middle_source_checks,
              "independent_action_reconstructions": middle_action_checks,
              "full_commutator_matrix_entries_reconstructed": reconstructed,
              "independent_Euler_checks": euler_checks, "independent_flavour_checks": flavour_checks,
              "independent_gauge_checks": gauge_checks, "case_counts": dict(kinds), "cases": rows,
              "points_claimed": 0, "complete_C04": False,
              "scope": "Receipt authentication, full native commutator reconstruction and exact contraction identities; no duplicate complete trace-opening replay and no invariant-span claim."}
    args.out.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps({key: value for key, value in report.items() if key != "cases"}, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
