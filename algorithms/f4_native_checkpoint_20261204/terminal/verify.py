"""Stdlib receipt audit and independent native gauge-tangent reconstruction."""
import argparse
from hashlib import sha256
import gzip
import json
from pathlib import Path
import random

HERE = Path(__file__).resolve().parent


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def pivots(rows, prime):
    basis = {}
    for raw in rows:
        row = [int(value) % prime for value in raw]
        for pivot, old in basis.items():
            scale = row[pivot]
            if scale:
                row = [(a - scale * b) % prime for a, b in zip(row, old)]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is not None:
            inverse = pow(row[pivot], -1, prime)
            basis[pivot] = [(value * inverse) % prime for value in row]
    return list(basis)


def inverse_matrix(matrix, prime):
    size = len(matrix)
    rows = [[int(x) % prime for x in row] + [int(i == j) for j in range(size)]
            for i, row in enumerate(matrix)]
    for column in range(size):
        chosen = next(i for i in range(column, size) if rows[i][column])
        rows[column], rows[chosen] = rows[chosen], rows[column]
        scale = pow(rows[column][column], -1, prime)
        rows[column] = [(scale * value) % prime for value in rows[column]]
        for i in range(size):
            if i != column and rows[i][column]:
                scale = rows[i][column]
                rows[i] = [(a - scale * b) % prime for a, b in zip(rows[i], rows[column])]
    return [row[size:] for row in rows]


def audit_tangents(coordinates, coefficients, generators, prime):
    flattened = [[0] * 676 for _ in range(52)]
    for a, entries in enumerate(generators):
        for i, j, value in entries:
            flattened[a][26 * i + j] = int(value)
    selected = pivots(flattened, prime)
    assert len(selected) == 52
    inverse = inverse_matrix([[row[i] for i in selected] for row in flattened], prime)
    first = []
    for row in coefficients[:4]:
        matrix = [[0] * 26 for _ in range(26)]
        for value, entries in zip(row, generators):
            for i, j, factor in entries:
                matrix[i][j] = (matrix[i][j] + value * int(factor)) % prime
        first.append(matrix)
    tangent_rows = []
    for entries in generators:
        combined = []
        for matrix in first:
            tangent = [[0] * 26 for _ in range(26)]
            for i, j, factor in entries:
                for k in range(26):
                    tangent[i][k] += int(factor) * matrix[j][k]
                    tangent[k][j] -= matrix[k][i] * int(factor)
            flat = [value % prime for row in tangent for value in row]
            projected = [flat[i] for i in selected]
            native = [sum(projected[j] * inverse[j][a] for j in range(52)) % prime
                      for a in range(52)]
            rebuilt = [0] * 676
            for value, source in zip(native, generators):
                for i, j, factor in source:
                    rebuilt[26 * i + j] = (rebuilt[26 * i + j] + value * int(factor)) % prime
            assert rebuilt == flat, "complete commutator reconstruction failed"
            combined.extend(native)
        tangent_rows.append(combined)
        assert sum(a * b for a, b in zip(combined, sum(coordinates, []))) % prime == 0
    gauge_rank = len(pivots(tangent_rows, prime))
    flavour_rows = []
    for j in range(4):
        for i in range(4):
            if i != j and (j == 3 or i < 3):
                row = [0] * 208
                row[52 * j:52 * (j + 1)] = coefficients[i]
                flavour_rows.append(row)
    weights = (4, 4, 4, 2)
    for j in (1, 2, 3):
        row = [0] * 208
        row[:52] = [-weights[j] * value for value in coefficients[0]]
        row[52 * j:52 * (j + 1)] = [4 * value for value in coefficients[j]]
        flavour_rows.append(row)
    assert len(flavour_rows) == 12
    for row in flavour_rows:
        assert sum(a * b for a, b in zip(row, sum(coordinates, []))) % prime == 0
    total_rank = len(pivots(tangent_rows + flavour_rows, prime))
    return {"independent_gauge_checks": 52, "full_commutator_coefficients_reconstructed": 52 * 4 * 676,
            "gauge_tangent_rank": gauge_rank, "gauge_plus_flavour_relation_rank": total_rank,
            "gradient_functional_rank_upper_bound_at_this_point": 208 - total_rank}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("receipt", type=Path, nargs="?", default=HERE / "receipt.json")
    parser.add_argument("--out", type=Path, default=HERE / "verification.json")
    args = parser.parse_args()
    registration = json.loads((HERE / "registration.json").read_text())
    assert sha256((HERE / "plan.json").read_bytes()).hexdigest() == registration["plan_sha256"]
    for name, value in registration["source_sha256"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == value, name
    plan = json.loads((HERE / "plan.json").read_text())
    result = json.loads(args.receipt.read_text())
    assert result["receipt_sha256"] == digest({k: v for k, v in result.items() if k != "receipt_sha256"})
    assert result["status"] == "complete" and result["points_claimed"] == 0 and result["complete_C04"] is False
    assert result["plan_sha256"] == registration["plan_sha256"]
    assert result["source_sha256"] == registration["source_sha256"]
    units = []
    for case in range(len(plan["cases"])):
        units.append(["opening", case, -1])
        units.extend(["coordinate", case, i] for i in range(208))
        units.append(["scalar", case, -1])
    assert result["completed_units"] == units and len(units) == 840
    assert sorted(result["opened"]) == ["0", "1", "2", "3"]
    assert [[r["case"], r["coordinate"]] for r in result["coordinate_checks"]] == [u[1:] for u in units if u[0] == "coordinate"]
    assert [r["case"] for r in result["scalar_checks"]] == list(range(4))
    scientific = {k: result[k] for k in ("plan_sha256", "source_sha256", "completed_units", "opened", "coordinate_checks", "scalar_checks")}
    assert result["scientific_sha256"] == digest(scientific)
    native = json.loads(gzip.decompress((HERE / "../../f4_resume_20261204/native26.json.gz").read_bytes()))["matrices"]
    cases = []
    for case, spec in enumerate(plan["cases"]):
        value, prime = result["opened"][str(case)], spec["prime"]
        coordinates = value["first_jet_coordinates"]
        assert len(coordinates) == 4 and all(len(row) == 52 for row in coordinates)
        assert all(isinstance(x, int) and 0 <= x < prime for row in coordinates for x in row)
        assert value["source_coordinate_count"] == 208 and value["opened_occurrences"] == 14
        assert value["native_degree"] == 14 and value["native_Taylor_weight"] == [4, 4, 4, 2]
        assert value["Q0"] == 0
        rng = random.Random(spec["seed"])
        coefficients = [[rng.randrange(-3, 4) for _ in range(52)] for _ in range(20)]
        contractions = [[sum(a * b for a, b in zip(row, source)) % prime
                         for source in coefficients[:4]] for row in coordinates]
        assert contractions == value["flavour_contractions"]
        for j, weight in enumerate((4, 4, 4, 2)):
            assert contractions[j][j] == weight * value["source"] % prime
        for j in range(4):
            for i in range(4):
                if i != j and (j == 3 or i < 3):
                    assert contractions[j][i] == 0
        assert value["Euler_contraction"] == sum(contractions[i][i] for i in range(4)) % prime == 14 * value["source"] % prime
        assert value["gauge_tangent_checks"] == [0] * 52
        assert [row["value"] for row in result["coordinate_checks"] if row["case"] == case] == sum(coordinates, [])
        assert result["scalar_checks"][case]["value"] == value["source"]
        tangent = audit_tangents(coordinates, coefficients, native, prime)
        cases.append({"case": case, "recipe_index": spec["recipe_index"], "prime": prime,
                      "nonzero_coordinates": sum(x != 0 for row in coordinates for x in row), **tangent})
    assert result["complete_native_coefficients"] == result["literal_coordinate_checks"] == 832
    assert result["literal_source_checks"] == result["Euler_checks"] == 4
    assert result["gauge_tangent_checks"] == 208 and result["flavour_identity_checks"] == 52
    assert result["stages"][0]["first_unit"] == 0 and result["stages"][-1]["last_completed_unit"] == 840
    for previous, current in zip(result["stages"], result["stages"][1:]):
        assert previous["last_completed_unit"] == current["first_unit"]
    assert result["resume_count"] == len(result["stages"]) - 1
    assert result["cpu_seconds"] == sum(row["cpu_seconds"] for row in result["stages"])
    assert result["peak_resident_memory_bytes"] == max(row["peak_resident_memory_bytes"] for row in result["stages"])
    report = {"schema": "f4-native-terminal-independent-audit-v1", "passed": True,
              "scientific_sha256": result["scientific_sha256"], "receipt_sha256": result["receipt_sha256"],
              "complete_native_coefficients": 832, "all_literal_coordinate_checks_authenticated": 832,
              "scalar_checks": 4, "Euler_checks": 4, "flavour_checks": 52,
              "independently_reconstructed_gauge_checks": 208, "cases": cases,
              "points_claimed": 0,
              "scope": "Full receipt authentication and separate native tangent reconstruction; no second full scalar derivative replay or complete invariant basis claim."}
    args.out.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps(report, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
