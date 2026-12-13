"""Independent literal-matrix review of the deliberately early minor stop."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from review_streaming import check_minor


PACKAGE = Path(__file__).resolve().parent


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def calculate(repository):
    registration_path = PACKAGE / "MINOR_GOAL_REGISTRATION.json"
    registration = json.loads(registration_path.read_bytes())
    native = repository / "algorithms/dual_singlets_20261118/taylor_hooks"
    for name, expected in registration["native_source_sha256"].items():
        assert digest(native/name) == expected
    for name, expected in registration["new_source_sha256"].items():
        assert digest(PACKAGE/name) == expected
    source_path = PACKAGE / "streamed_cartan_minor_goal.cpp"
    source = source_path.read_text()
    previous = (PACKAGE/"streamed_cartan_checkpointed.cpp").read_text()
    assert source.split("struct Tail {", 1)[1].split("int main(", 1)[0] == previous.split("struct Tail {", 1)[1].split("int main(", 1)[0]
    directory = PACKAGE / "data/minor-goal-control-y3"
    receipt = json.loads((directory/"attempt-001.json").read_bytes())
    assert receipt["status"] == "validated_minor"
    assert receipt["registration_sha256"] == digest(registration_path)
    saved_path = directory/receipt["stdout"]
    assert digest(saved_path) == receipt["stdout_sha256"]
    saved = json.loads(saved_path.read_bytes())
    complete = json.loads((PACKAGE/"data/target-control-y3/attempt-001.stdout.json").read_bytes())
    for field in ("cochains", "target_cochains", "target_skeletons", "sector", "seed", "prime"):
        assert saved[field] == complete[field]
    assert not saved["classical_functional_sweep_complete"]
    assert saved["outgoing_rows"] < complete["outgoing_rows"]
    assert saved["joint_rows"]-saved["outgoing_rows"] == complete["joint_rows"]-complete["outgoing_rows"]
    marker = "        std::copy(input.begin(), input.end(), row.begin());"
    assert source.count(marker) == 1
    source = source.replace(marker, marker + r'''
        static std::ofstream review_rows(std::getenv("WARD_REVIEW_ROWS"));
        review_rows << number;
        for (auto entry : input) review_rows << ' ' << entry;
        review_rows << '\n';
''')
    with TemporaryDirectory(prefix="su3-minor-goal-review-") as temporary:
        build = Path(temporary)
        instrumented, binary, rows_path = build/"instrumented.cpp", build/"instrumented", build/"rows.txt"
        instrumented.write_text(source)
        subprocess.run(["c++", "-std=c++17", "-O2", "-I", str(native/"native"), "-I", str(native),
                        str(instrumented), "-o", str(binary)], check=True, capture_output=True, timeout=60)
        result = subprocess.run([str(binary), "SU3", *map(str, saved["sector"]), str(saved["length"]),
                                 str(saved["prime"]), str(saved["seed"]), "joint"],
                                check=True, capture_output=True, text=True, timeout=60,
                                env={**os.environ, "WARD_REVIEW_ROWS": str(rows_path),
                                     "SU3_NATIVE_MINOR_GOAL": str(saved["minor_goal"]),
                                     "SU3_NATIVE_CHECKPOINT_PATH": str(build/"checkpoint.json")})
        replay = json.loads(result.stdout)
        assert {k: v for k, v in saved.items() if k != "seconds"} == {k: v for k, v in replay.items() if k != "seconds"}
        rows = []
        for line in rows_path.read_text().splitlines():
            index, *row = map(int, line.split())
            assert index == len(rows) and len(row) == saved["cochains"]
            rows.append(row)
        assert len(rows) == saved["joint_rows"]
        outgoing = check_minor(saved["outgoing"], rows[:saved["outgoing_rows"]], saved["cochains"], saved["prime"])
        joint = check_minor(saved["outgoing_and_Cartan"], rows, saved["cochains"], saved["prime"])
        checkpoint = json.loads((build/"checkpoint.json").read_bytes())
        assert checkpoint["stage"] == "all_Cartan_rows_added"
        assert checkpoint["minor"] == saved["outgoing_and_Cartan"]
        assert checkpoint["evaluated_rows"] == len(rows)
        return dict(schema="su3-minor-goal-independent-review-v1",
                    registration_sha256=digest(registration_path), source_sha256=digest(source_path),
                    instrumented_source_sha256=digest(instrumented), source_coordinates=saved["cochains"],
                    full_target_coordinates=saved["target_cochains"], full_target_skeletons=saved["target_skeletons"],
                    visited_target_skeletons=saved["visited_target_skeletons"],
                    outgoing_rows=saved["outgoing_rows"], Cartan_rows=saved["joint_rows"]-saved["outgoing_rows"],
                    outgoing=outgoing, joint=joint, complete_literal_matrix=rows,
                    classical_functional_sweep_complete=False,
                    source_and_target_inventories_equal_frozen_driver=True,
                    all_Cartan_rows_retained=True, score_change=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    args = parser.parse_args()
    result = calculate(args.repository)
    (PACKAGE/"review_minor_goal.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({k: v for k, v in result.items() if k != "complete_literal_matrix"}))
