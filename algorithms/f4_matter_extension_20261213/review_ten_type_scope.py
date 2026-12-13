"""Independent scope and exact ghost-kernel audit for the ten-type packet.

This audits the complete inventories, inherited pins and retained directions.
It does not certify the unfinished coupled rank or replace native scalar
membership checks.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(path):
    value = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            value.update(block)
    return value.hexdigest()


def rational_rank(rows, columns):
    basis = {}
    for original in rows:
        row = list(map(Fraction, original))
        for pivot, vector in sorted(basis.items()):
            scale = row[pivot]
            if scale:
                row = [a-scale*b for a,b in zip(row, vector)]
        pivot = next((i for i,value in enumerate(row) if value), None)
        if pivot is not None:
            scale = row[pivot]
            basis[pivot] = [value/scale for value in row]
    return len(basis)


def audit(work):
    source_paths = set()
    original_path = HERE/"TEN_TYPE_REGISTRATION.json"
    original = json.loads(original_path.read_bytes())
    snapshot_path = HERE/"ten-type-start-snapshot.json"
    snapshot = json.loads(snapshot_path.read_bytes())
    for relative, expected in snapshot["campaign_manifest"]["source_sha256"].items():
        path = ROOT/relative
        assert digest(path) == expected
        source_paths.add(path)
    registrations = {}
    for name, field in (("TEN_TYPE_RESUME_REGISTRATION.json", "resume_source_sha256"),
                        ("TEN_TYPE_SPECTATOR_REGISTRATION.json", "source_sha256")):
        path = HERE/name
        value = json.loads(path.read_bytes())
        for relative, expected in value[field].items():
            source = HERE/relative
            assert digest(source) == expected
            source_paths.add(source)
        assert value["resource_ceiling"] == original["resource_ceiling"]
        assert value["overall_deadline_utc"] == "2026-12-13T18:01:29.433443+00:00"
        assert value["old_homogeneous_dual_coordinates_required"] == 2
        assert value["compatibility_rows_required"] == 2
        assert value["score_credit"] == 0
        registrations[name] = digest(path)

    character_path = ROOT/"algorithms/physical_to80_20261213/f4_schur333.json"
    character = {tuple(row["highest_weight"]):row["multiplicity"]
                 for row in json.loads(character_path.read_bytes())["decomposition"]}
    ghost_path = HERE/"ten-type-ghost-review.json"
    ghost = json.loads(ghost_path.read_bytes())
    assert ghost["passed"] and ghost["score_credit"] == 0
    for name, expected in ghost["source_sha256"].items():
        assert digest(HERE/name) == expected
        source_paths.add(HERE/name)
    for name, expected in ghost["input_sha256"].items():
        assert digest(HERE/"data"/name) == expected
    directions_path = HERE/"ten-type-retained-ghost-directions.json"
    directions = json.loads(directions_path.read_bytes())
    assert directions["input_sha256"] == digest(HERE/"data/ten-type-ghost-selected.txt")
    assert len(ghost["records"]) == len(directions["records"]) == len(original["input_types"]) == 10
    records = []
    for index,(factor, retained) in enumerate(zip(ghost["records"], directions["records"])):
        weight = factor["input_weight"]
        scalar, copies = factor["scalar_copies"], factor["ghost_copies"]
        assert weight == retained["weight"] == original["input_types"][index]
        assert scalar == retained["scalar_copies"] == original["scalar_copies"][index] == character[tuple(weight)]
        assert copies == original["ghost_copies"][index]
        coefficients = list(map(Fraction, factor["selected_coefficients"]))
        assert coefficients == list(map(Fraction, retained["native_ghost_coefficients"]))
        assert len(coefficients) == copies and all(coefficients)
        assert factor["all_reconstructed_colours"] == 52
        assert factor["selected_ghost_word"] == [20,21,45,47]
        vectors = retained["primitive_integer_kernel_vectors_per_scalar_copy"]
        assert len(vectors) == copies-1
        assert all(len(row) == copies and sum(x*y for x,y in zip(row,coefficients)) == 0 for row in vectors)
        assert rational_rank(vectors, copies) == copies-1
        assert retained["directions"] == scalar*(copies-1)
        records.append(dict(input_weight=weight, scalar_copies=scalar, ghost_copies=copies,
                            exact_nonzero_ghost_coefficients=list(map(str,coefficients)),
                            retained_directions=scalar*(copies-1),
                            all_displayed_ghost_kernel_dot_products_zero=True,
                            exact_kernel_rank_per_scalar_copy=copies-1))
    assert sum(row["scalar_copies"] for row in records) == 525
    assert sum(row["ghost_copies"] for row in records) == 18
    assert sum(row["scalar_copies"]*row["ghost_copies"] for row in records) == 1117
    assert sum(row["retained_directions"] for row in records) == 592
    assert sum(row["all_adjoint_output_types"] for row in ghost["records"]) == 171

    controls_path = HERE/"ten-type-factored-controls.json"
    controls = json.loads(controls_path.read_bytes())
    assert controls["source_sha256"] == digest(HERE/"ten_type_factored.cpp")
    assert controls["all_spectator_types"] == 53 and controls["all_spectator_copies"] == 202
    checked_control = controls["controls"][1]
    assert checked_control["input_weight"] == [0,0,0,6]
    native_path, reconstructed_path = work/"0006/marked.txt", work/"0006/marked-reconstructed.txt"
    assert digest(native_path) == checked_control["native_sha256"]
    assert digest(reconstructed_path) == checked_control["native_sha256"]
    blocks = 0
    with native_path.open("rb") as first, reconstructed_path.open("rb") as second:
        while True:
            a,b = first.read(2**20), second.read(2**20)
            assert a == b
            if not a:
                break
            blocks += 1
    with native_path.open() as stream:
        copies, rows = map(int,stream.readline().split())
        assert copies == 37 and rows == 50121
        assert sum(1 for line in stream) == rows
    assert native_path.stat().st_size == checked_control["native_bytes"] == 106271653
    return dict(schema="f4-ten-type-independent-scope-review-v1", passed=True,
                source_sha256={str(path.relative_to(ROOT)):digest(path) for path in sorted(source_paths)},
                original_registration_sha256=digest(original_path),
                continuation_registrations=registrations,
                start_snapshot_sha256=digest(snapshot_path), complete_character_sha256=digest(character_path),
                ghost_review_sha256=digest(ghost_path), retained_directions_sha256=digest(directions_path),
                inverse_controls_sha256=digest(controls_path),
                complete_scalar_copies=525, complete_ghost_copies=18, original_variables=1117,
                exact_front_factor_rank=525, exact_front_factor_kernel=592,
                adjoint_input_output_routes=171, exact_direction_checks=records,
                independently_compared_inverse_control=dict(input_weight=[0,0,0,6], scalar_copies=37,
                    complete_native_rows=50121, native_bytes=106271653, all_bytes_equal=True,
                    native_sha256=digest(native_path)),
                complete_spectator_types=53, complete_spectator_copies=202,
                complete_scalar_membership_for_all_ten_types_asserted=False,
                complete_coupled_marked_rank_asserted=False,
                old_homogeneous_dual_coordinates_required=2, compatibility_rows_required=2,
                score_credit=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,required=True)
    args = parser.parse_args()
    result = audit(args.work)
    result["review_source_sha256"] = digest(Path(__file__))
    (HERE/"review_ten_type_scope.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({key:value for key,value in result.items() if key not in ("source_sha256","exact_direction_checks")}))
