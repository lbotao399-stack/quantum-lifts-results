"""Independent same-evidence check for the prospective extended run profile."""
from hashlib import sha256
import json
from pathlib import Path


PACKAGE = Path(__file__).resolve().parent


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def calculate():
    original_path = PACKAGE/"MINOR_GOAL_REGISTRATION.json"
    extended_path = PACKAGE/"EXTENDED_REGISTRATION.json"
    original, extended = [json.loads(path.read_bytes()) for path in (original_path, extended_path)]
    for registration in (original, extended):
        for name, expected in registration["new_source_sha256"].items():
            assert digest(PACKAGE/name) == expected
    assert extended["parent_registration_sha256"] == digest(original_path)
    for key in ("baseline", "weights", "lengths", "calculations", "primes", "native_source_commit",
                "native_source_sha256", "acceptance", "score_change"):
        assert original[key] == extended[key]
    assert original["new_source_sha256"]["streamed_cartan_minor_goal.cpp"] == extended["new_source_sha256"]["streamed_cartan_minor_goal.cpp"]
    assert (PACKAGE/"run_minor_goal.py").read_text().replace('"MINOR_GOAL_REGISTRATION.json"', '"EXTENDED_REGISTRATION.json"') == (PACKAGE/"run_extended.py").read_text()
    assert all(extended["minor_goals"][key] == value for key, value in original["minor_goals"].items())
    records, raw = [], []
    for dirname, registration_path in (("minor-goal-control-y3", original_path),
                                       ("extended-same-evidence-y3", extended_path)):
        directory = PACKAGE/"data"/dirname
        receipt = json.loads((directory/"attempt-001.json").read_bytes())
        assert receipt["status"] == "validated_minor"
        assert receipt["registration_sha256"] == digest(registration_path)
        path = directory/receipt["stdout"]
        assert digest(path) == receipt["stdout_sha256"]
        records.append(receipt)
        raw.append(json.loads(path.read_bytes()))
    assert records[0]["native_arguments"] == records[1]["native_arguments"]
    assert {k: v for k, v in raw[0].items() if k != "seconds"} == {k: v for k, v in raw[1].items() if k != "seconds"}
    return dict(schema="su3-independent-resource-profile-comparison-v1",
                original_registration_sha256=digest(original_path), extended_registration_sha256=digest(extended_path),
                unchanged_native_cpp_sha256=digest(PACKAGE/"streamed_cartan_minor_goal.cpp"),
                wrapper_only_changes_registration_filename=True,
                original_resources=original["resources"], extended_resources=extended["resources"],
                same_evidence_all_mathematical_fields_equal=True,
                unchanged_original_stopping_goals=original["minor_goals"],
                newly_declared_lower_bound_goals={k: v for k, v in extended["minor_goals"].items() if k not in original["minor_goals"]},
                control_complete_source=raw[0]["cochains"], control_outgoing_lower_rank=raw[0]["outgoing"]["rank"],
                control_joint_lower_rank=raw[0]["outgoing_and_Cartan"]["rank"],
                scope="Additional unscored scientific runs only. Original failed runs, benchmark budgets and acceptance gates remain unchanged.",
                score_change=0)


if __name__ == "__main__":
    result = calculate()
    (PACKAGE/"review_resource_profile.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result))
