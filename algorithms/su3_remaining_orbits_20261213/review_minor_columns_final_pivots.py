"""Independent audit of the input-only final-pivot selection revision."""
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CONTINUATION = ROOT/"algorithms/su3_native_continuation_20261213"
sys.path.insert(0,str(CONTINUATION))
from review_streaming import check_minor


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    original_path = HERE/"MINOR_COLUMNS_REGISTRATION.json"
    revised_path = HERE/"MINOR_COLUMNS_FINAL_PIVOTS_REGISTRATION.json"
    original, revised = (json.loads(path.read_bytes()) for path in (original_path,revised_path))
    assert revised["parent_column_registration_sha256"] == digest(original_path)
    assert revised["native_source_sha256"] == original["native_source_sha256"]
    assert revised["cases"] == original["cases"]
    assert revised["resources"] == original["resources"]
    for field in ("source_sha256","input_sha256"):
        for relative, expected in revised[field].items():
            assert digest(ROOT/relative) == expected
    assert digest(HERE/"native_minor_columns.cpp") == original["source_sha256"][str((HERE/"native_minor_columns.cpp").relative_to(ROOT))]
    old_wrapper = (HERE/"run_minor_columns.py").read_text()
    revised_wrapper = (HERE/"run_minor_columns_final_pivots.py").read_text()
    assert revised_wrapper == old_wrapper.replace("MINOR_COLUMNS_REGISTRATION.json", "MINOR_COLUMNS_FINAL_PIVOTS_REGISTRATION.json").replace("selection-plan.json", "selection-plan-final-pivots.json")
    old_plans = json.loads((HERE/"minor_column_inputs/selection-plan.json").read_bytes())
    plans = json.loads((HERE/"minor_column_inputs/selection-plan-final-pivots.json").read_bytes())
    assert plans["length-3"] == old_plans["length-3"]
    plan = plans["length-8"]
    selected = plan["selected_full_source_columns"]
    assert selected == sorted(set(selected)) and len(selected) == 3180
    assert all(0 <= index < 6006 for index in selected)
    parent_path = HERE/"minor_column_inputs/length-8-finalized-parent-attempt.json"
    checkpoint_path = HERE/"minor_column_inputs/length-8-finalized-pivot-snapshot.json"
    parent, checkpoint = (json.loads(path.read_bytes()) for path in (parent_path,checkpoint_path))
    assert parent["status"] in ("timeout","native_failed")
    assert parent["checkpoint_sha256"] == digest(checkpoint_path)
    assert plan["parent_attempt_sha256"] == digest(parent_path)
    assert plan["parent_checkpoint_sha256"] == digest(checkpoint_path)
    assert parent["checkpoint_rank_lower_bound"] == checkpoint["minor"]["rank"] == 2174
    assert checkpoint["stage"] == "classical_partial" and checkpoint["cochains"] == 6006
    assert plan["known_pivot_columns"] == checkpoint["minor"]["columns"]
    assert set(plan["known_pivot_columns"]) <= set(selected)
    offset, complete_small_skeletons, complete_small_coordinates = 0,0,0
    complete = json.loads((HERE/"minor_column_inputs/length-8-complete-plan.json").read_bytes())
    assert len(plan["skeleton_selection"]) == len(complete["source_skeletons"]) == 12
    for row, expected in zip(plan["skeleton_selection"],complete["source_skeletons"]):
        assert {key:row[key] for key in ("key","offset","dimension")} == expected
        assert row["offset"] == offset
        count = sum(offset <= index < offset+row["dimension"] for index in selected)
        assert count == row["selected_count"] > 0
        if row["dimension"] <= 149:
            assert count == row["dimension"]
            complete_small_skeletons += 1
            complete_small_coordinates += count
        offset += row["dimension"]
    assert offset == 6006 and complete_small_skeletons == 5
    control_path = HERE/"data/minor-columns-final-pivots-control/attempt-001.json"
    control = json.loads(control_path.read_bytes())
    assert control["status"] == "validated_literal_minor"
    assert control["registration_sha256"] == digest(revised_path)
    raw_path = control_path.parent/control["stdout"]
    assert digest(raw_path) == control["stdout_sha256"]
    raw = json.loads(raw_path.read_bytes())
    first = json.loads((HERE/"data/minor-columns-control/attempt-001.stdout.json").read_bytes())
    assert {k:v for k,v in raw.items() if k != "seconds"} == {k:v for k,v in first.items() if k != "seconds"}
    original_matrix = json.loads((CONTINUATION/"review_minor_goal.json").read_bytes())["complete_literal_matrix"][:52]
    minor = check_minor(raw["outgoing"],original_matrix,44,1000003)
    output = dict(schema="su3-final-pivots-independent-review-v1",passed=True,
                  source_sha256=digest(Path(__file__)), registration_sha256=digest(revised_path),
                  unchanged_native_cpp_sha256=digest(HERE/"native_minor_columns.cpp"),
                  source_and_elimination_unchanged=True, wrapper_only_path_substitutions=True,
                  complete_source_coordinates=6006, evaluated_original_columns=3180,
                  complete_source_skeletons=12, previous_certified_pivots_retained=2174,
                  small_skeletons_kept_completely=complete_small_skeletons,
                  small_skeleton_coordinates_kept_completely=complete_small_coordinates,
                  control_all_mathematical_fields_equal=True,control_minor=minor,
                  score_change=0,
                  scope="Input-only prospective minor selection. The actual2180 lower bound must still be witnessed; no complete dimension or two-prime acceptance rule changes.")
    (HERE/"review_minor_columns_final_pivots.json").write_text(json.dumps(output,indent=2)+"\n")
    print(json.dumps(output))


if __name__ == "__main__":
    main()
