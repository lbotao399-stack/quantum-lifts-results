"""Independent literal-submatrix audit of the registered column-minor driver.

The bounded control captures every evaluated coefficient and compares it with
the independently saved full-source literal matrix. It does not change the
native source or infer any uncomputed rank.
"""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

PACKAGE = Path(__file__).resolve().parent
ROOT = PACKAGE.parents[1]
CONTINUATION = ROOT/"algorithms/su3_native_continuation_20261213"
sys.path.insert(0, str(CONTINUATION))
from review_streaming import check_minor, rank_modulo


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def calculate(repository):
    registration_path = PACKAGE/"MINOR_COLUMNS_REGISTRATION.json"
    registration = json.loads(registration_path.read_bytes())
    native = repository/"algorithms/dual_singlets_20261118/taylor_hooks"
    for field in ("source_sha256", "input_sha256"):
        for relative, expected in registration[field].items():
            assert digest(ROOT/relative) == expected
    for relative, expected in registration["native_source_sha256"].items():
        assert digest(native/relative) == expected

    source_path = PACKAGE/"native_minor_columns.cpp"
    source = source_path.read_text()
    full_source = (CONTINUATION/"streamed_cartan_minor_goal.cpp").read_text()
    for marker, end in (("    Lev source;", "    if (source.dim > 8000000"),
                        ("    void insert(", "    size_t rank()")):
        first = source.split(marker, 1)[1].split(end, 1)[0]
        second = full_source.split(marker, 1)[1].split(end, 1)[0]
        # Only the old explanatory overflow comment separates the blocks.
        first = "\n".join(line for line in first.splitlines() if not line.strip().startswith("//"))
        second = "\n".join(line for line in second.splitlines() if not line.strip().startswith("//"))
        assert first == second
    assert "generators.push_back(source.sk[si].gens[local]);" in source
    assert "q0_rows(sector, evaluated, target)" in source
    assert "column = full_columns.at(column);" in source
    plans = json.loads((PACKAGE/"minor_column_inputs/selection-plan.json").read_bytes())
    checked_plans = {}
    for name, plan in plans.items():
        complete_path = PACKAGE/f"minor_column_inputs/{name}-complete-plan.json"
        complete = json.loads(complete_path.read_bytes())
        assert complete["complete_source_dimension"] == plan["complete_source_dimension"]
        selected = plan["selected_full_source_columns"]
        assert selected == sorted(set(selected))
        assert all(0 <= value < complete["complete_source_dimension"] for value in selected)
        assert set(plan["known_pivot_columns"]) <= set(selected)
        assert len(plan["known_pivot_columns"]) == plan["known_pivots_count"]
        offset = 0
        for actual, expected in zip(plan["skeleton_selection"], complete["source_skeletons"]):
            assert {key: actual[key] for key in ("key", "offset", "dimension")} == expected
            assert actual["offset"] == offset
            count = sum(offset <= value < offset+actual["dimension"] for value in selected)
            assert count == actual["selected_count"] > 0
            offset += actual["dimension"]
        assert len(plan["skeleton_selection"]) == len(complete["source_skeletons"])
        assert offset == complete["complete_source_dimension"]
        checked_plans[name] = dict(complete_source_coordinates=offset,
                                  evaluated_original_columns=len(selected),
                                  complete_skeletons=len(complete["source_skeletons"]),
                                  original_pivot_columns_included=plan["known_pivots_count"])

    case = registration["cases"]["control-length-3"]
    receipt_path = PACKAGE/"data/minor-columns-control/attempt-001.json"
    receipt = json.loads(receipt_path.read_bytes())
    assert receipt["registration_sha256"] == digest(registration_path)
    assert receipt["status"] == "validated_literal_minor"
    saved_path = receipt_path.parent/receipt["stdout"]
    assert digest(saved_path) == receipt["stdout_sha256"]
    saved = json.loads(saved_path.read_bytes())
    full_matrix_path = CONTINUATION/"review_minor_goal.json"
    full_review = json.loads(full_matrix_path.read_bytes())
    complete_rows = full_review["complete_literal_matrix"][:saved["outgoing_rows"]]
    assert len(complete_rows) == 52 and all(len(row) == 44 for row in complete_rows)
    selected = plans[case["selection_plan"]]["selected_full_source_columns"]
    marker = "        std::copy(input.begin(), input.end(), row.begin());"
    assert source.count(marker) == 1
    instrumented = source.replace(marker, marker+r'''
        static std::ofstream review_rows(std::getenv("SU3_REVIEW_MINOR_ROWS"));
        review_rows << number;
        for (auto entry : input) review_rows << ' ' << entry;
        review_rows << '\n';
''')
    with TemporaryDirectory(prefix="su3-selected-column-review-") as temporary:
        build = Path(temporary)
        source_copy, binary = build/"instrumented.cpp", build/"instrumented"
        source_copy.write_text(instrumented)
        columns_path, matrix_path = build/"columns.txt", build/"rows.txt"
        columns_path.write_text("\n".join(map(str, selected))+"\n")
        subprocess.run(["c++", "-std=c++17", "-O2", "-I", str(native/"native"), "-I", str(native),
                        str(source_copy), "-o", str(binary)], check=True, capture_output=True, timeout=60)
        replay = subprocess.run([str(binary), "SU3", *map(str, saved["sector"]), str(saved["length"]),
                                 str(saved["prime"]), str(saved["seed"]), "edge", str(columns_path),
                                 str(saved["minor_goal"])], check=True, capture_output=True, text=True,
                                timeout=30, env={**os.environ, "SU3_REVIEW_MINOR_ROWS":str(matrix_path)})
        raw = json.loads(replay.stdout)
        assert {k:v for k,v in raw.items() if k != "seconds"} == {k:v for k,v in saved.items() if k != "seconds"}
        rows = []
        for line in matrix_path.read_text().splitlines():
            number, *values = map(int, line.split())
            assert number == len(rows) and len(values) == len(selected)
            assert values == [complete_rows[number][column] for column in selected]
            rows.append(values)
        assert len(rows) == saved["outgoing_rows"]
        assert rank_modulo(rows, len(selected), saved["prime"]) == saved["outgoing"]["rank"]
        determinant = check_minor(saved["outgoing"], complete_rows, 44, saved["prime"])
        return dict(schema="su3-literal-minor-columns-independent-review-v1",
                    review_source_sha256=digest(Path(__file__)),
                    registration_sha256=digest(registration_path), source_sha256=digest(source_path),
                    native_coordinate_source_sha256=digest(native/"native/levels.h"),
                    independent_full_matrix_sha256=digest(full_matrix_path),
                    original_control_receipt_sha256=digest(receipt_path),
                    complete_source_builder_unchanged=True, row_profile_insert_unchanged=True,
                    full_column_map_strictly_increasing=True, plans=checked_plans,
                    control=dict(full_source_coordinates=44, full_target_coordinates=488,
                                 evaluated_original_columns=len(selected), literal_rows=len(rows),
                                 literal_entries_compared=len(rows)*len(selected),
                                 every_entry_equals_original_full_matrix=True,
                                 exact_integer_minor=determinant,
                                 independently_captured_selected_matrix=rows),
                    acceptance="Only an actual full-map rank lower bound. No source dimension is replaced by the evaluated-column count; two-prime full-map acceptance remains separate.",
                    score_change=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    args = parser.parse_args()
    result = calculate(args.repository)
    (PACKAGE/"review_minor_columns.json").write_text(json.dumps(result, indent=2)+"\n")
    concise = {key:value for key,value in result.items() if key != "control"}
    concise["control"] = {key:value for key,value in result["control"].items() if key != "independently_captured_selected_matrix"}
    print(json.dumps(concise))
