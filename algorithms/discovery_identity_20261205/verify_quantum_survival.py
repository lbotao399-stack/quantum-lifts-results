#!/usr/bin/env python3
"""Independent character and arithmetic audit of a quantum assembly.

The generic assembler and producer character implementation are not imported.
Complete finite characters use literal rim strips and ordered contents;
the stable character uses closed superforms and logarithmic recurrence.
Upstream literal native minor replays are authenticated, not relabelled
as new replays by this composition audit.
"""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import resource
import time

from verify_quantum_inventory import stable_dimension


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CHARACTER = ROOT / "algorithms/discovery_character_20261205/independent_check.py"
spec = importlib.util.spec_from_file_location("quantum_independent_characters", CHARACTER)
independent_characters = importlib.util.module_from_spec(spec)
spec.loader.exec_module(independent_characters)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bareiss(rows):
    matrix = [list(map(int, row)) for row in rows]
    if not matrix:
        return 1
    previous, sign, size = 1, 1, len(matrix)
    assert all(len(row) == size for row in matrix)
    for column in range(size - 1):
        pivot = next((i for i in range(column, size) if matrix[i][column]), None)
        if pivot is None:
            return 0
        if pivot != column:
            matrix[column], matrix[pivot] = matrix[pivot], matrix[column]
            sign = -sign
        diagonal = matrix[column][column]
        for i in range(column + 1, size):
            for j in range(column + 1, size):
                value = matrix[i][j] * diagonal - matrix[i][column] * matrix[column][j]
                assert value % previous == 0
                matrix[i][j] = value // previous
            matrix[i][column] = 0
        previous = diagonal
    return sign * matrix[-1][-1]


def run(manifest_path, receipt_path):
    manifest = json.loads(Path(manifest_path).read_text())
    receipt = json.loads(Path(receipt_path).read_text())
    assert receipt["passed"] is True
    assert receipt["schema"] == "complete-two-order-symplectic-quantum-survival-v1"
    assert receipt["manifest_sha256"] == sha256(manifest_path)
    for path, digest in receipt["input_sha256"].items():
        assert sha256(ROOT / path) == digest, path
    for path, digest in receipt["source_sha256"].items():
        assert sha256(ROOT / path) == digest, path
    rank = manifest["rank"]
    assert receipt["rank"] == rank >= 3
    parent = {"weight": [1, 1, 2 * rank - 1, 2, 2], "length": 2 * rank + 3}
    assert receipt["parent"] == parent
    expected_corrections, expected_residuals, expected_incoming = [], [], []
    for order in range(min(parent["weight"][2:]) + 1):
        weight = [parent["weight"][i] + (order if i < 2 else -order) for i in range(5)]
        expected_corrections.append({"order": order, "weight": weight, "length": parent["length"] - order})
        if order:
            expected_residuals.append({"order": order, "weight": weight,
                                       "length": parent["length"] + 1 - order})
    for order in range(1, min(parent["weight"][:2]) + 1):
        expected_incoming.append({"order": order,
            "weight": [parent["weight"][i] + (-order if i < 2 else order) for i in range(5)],
            "length": parent["length"] - 1 + order})
    channels = receipt["complete_quantum_channels"]
    assert channels["corrections"] == expected_corrections
    assert channels["outgoing_residuals"] == expected_residuals
    assert channels["incoming_sources"] == expected_incoming
    assert len(expected_corrections) == 3 and len(expected_residuals) == 2 and len(expected_incoming) == 1
    for role, expected in (("incoming", expected_incoming[0]), ("first_outgoing", expected_residuals[0])):
        row = receipt["zero_channels"][role]
        assert row["weight"] == expected["weight"] and row["length"] == expected["length"]
        assert row["finite_cohomology_dimension"] == 0 and row["length"] % 2 == 1
        evidence = manifest["zero_channels"][role]
        proof = json.loads((ROOT / evidence["receipt"]["path"]).read_text())
        peer = json.loads((ROOT / evidence["independent_review"]["path"]).read_text())
        assert peer["passed"] is True
        if evidence["kind"] == "accepted-Sp4-final-composition":
            assert rank == 4 and peer["closure_receipt_sha256"] == evidence["receipt"]["sha256"]
            assert peer["boundary_exact_rational_rank"] + peer["augmented_exact_rational_rank"] == 311
            full = proof["complete_incoming_source"]
            assert full["dimension"] - full["incoming_rank"] - full["outgoing_rank"] == 0
            assert proof["first_outgoing_target_cohomology"] == 0
        else:
            assert proof["status"] == "proved-zero" and proof["fortuitous_dimension"] == 0
            assert peer["complete_even_highest_weight_sector_all_fermion_degrees"] is True
            assert peer["fortuitous_relation_quotient_dimension"] == 0
            assert peer["source_identity_image_rank"] + peer["joint_target_rank"] == peer["target_highest_identity_dimension"]
    target = expected_residuals[1]
    dimension_path = ROOT / manifest["second_target"]["dimension"]["path"]
    dimension = json.loads(dimension_path.read_text())
    independent_rows = []
    for length in (target["length"], target["length"] + 1):
        stable = independent_characters.highest_dimension(target["length"] + 1, tuple(target["weight"]), length)
        finite = independent_characters.highest_dimension(rank, tuple(target["weight"]), length)
        independent_rows.append({"length": length, "stable_fermion_pieces": stable,
            "finite_fermion_pieces": finite, "stable_dimension": sum(stable.values()),
            "finite_dimension": sum(finite.values()), "identity_dimension": sum(stable.values()) - sum(finite.values())})
    assert independent_rows == dimension["complete_characters"]
    stable = stable_dimension(tuple(target["weight"]), target["length"])
    assert stable["dimension"] == dimension["stable_cohomology_dimension"]
    finite_h = stable["dimension"] + independent_rows[1]["identity_dimension"] - independent_rows[0]["identity_dimension"]
    assert finite_h == dimension["finite_cohomology_dimension"] == receipt["second_target"]["finite_cohomology_dimension"]
    cartan = json.loads((ROOT / manifest["second_target"]["finite_Cartan"]["path"]).read_text())
    cartan_peer = json.loads((ROOT / manifest["second_target"]["independent_review"]["path"]).read_text())
    assert cartan_peer["passed"] is True
    assert cartan_peer["certificate_sha256"] == manifest["second_target"]["finite_Cartan"]["sha256"]
    assert cartan["rank"] == cartan_peer["rank"] == rank
    assert cartan["finite_minor"]["order"] == cartan_peer["minor_order"] == finite_h
    determinant = bareiss(cartan["finite_minor"]["matrix"])
    assert determinant != 0
    assert determinant == int(cartan["finite_minor"]["determinant_integer"]) == int(cartan_peer["determinant_integer"])
    assert cartan_peer["highest_native_cycles_checked"] == finite_h
    assert cartan_peer["direct_colour_minor_entries"] == finite_h ** 2
    assert receipt["second_target"]["Cartan_kernel_on_cohomology"] == 0
    conclusion = receipt["conclusions"]
    assert conclusion["higher_outgoing_orders_absent_from"] == 3
    assert conclusion["higher_incoming_orders_absent_from"] == 2
    assert conclusion["all_nonzero_classical_parent_classes_have_formal_completion"] is True
    assert conclusion["all_nonzero_classical_parent_classes_survive_Laurent_localization"] is True
    assert receipt["classical_parent_nonzero_existence_proved_by_this_assembler"] is False
    assert receipt["explicit_O1_O2_arrays_supplied"] is False and receipt["physical_claim"] is False
    paths = (Path(__file__).resolve(), HERE / "verify_quantum_inventory.py", CHARACTER,
             ROOT / "algorithms/symplectic_independent_20261204/characters.py")
    return {"schema": "independent-quantum-survival-composition-v1", "passed": True,
            "rank": rank, "parent": parent, "manifest_sha256": sha256(manifest_path),
            "receipt_sha256": sha256(receipt_path), "complete_characters": independent_rows,
            "stable_cohomology_by_closed_superforms": stable,
            "finite_second_target_cohomology": finite_h, "actual_finite_Cartan_minor_order": finite_h,
            "finite_Cartan_determinant_integer": str(determinant),
            "upstream_literal_native_reviews_authenticated": True,
            "upstream_full_native_coefficient_replay_repeated": False,
            "adopted_hypotheses": receipt["adopted_hypotheses"],
            "scope": "Independent charge enumeration, complete character recomputation and determinant arithmetic; composed upstream native reviews retain their stated scopes.",
            "source_sha256": {str(p.relative_to(ROOT)): sha256(p) for p in paths}, "new_score_points": 0}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    wall, cpu = time.monotonic_ns(), time.process_time_ns()
    result = run(args.manifest, args.receipt)
    result["resources"] = {"wall_ns": time.monotonic_ns() - wall,
                           "CPU_ns": time.process_time_ns() - cpu,
                           "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024}
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "rank": result["rank"], "finite_second_target_cohomology":
                      result["finite_second_target_cohomology"], "resources": result["resources"]}))


if __name__ == "__main__":
    main()
