"""Focused independent audit of the separately frozen checkpoint driver."""
from hashlib import sha256
import json
from pathlib import Path


PACKAGE = Path(__file__).resolve().parent


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def calculate():
    registration_path = PACKAGE / "CHECKPOINT_REGISTRATION.json"
    registration = json.loads(registration_path.read_bytes())
    for name, expected in registration["new_source_sha256"].items():
        assert digest(PACKAGE / name) == expected
    frozen = (PACKAGE / "streamed_cartan.cpp").read_text()
    checkpointed = (PACKAGE / "streamed_cartan_checkpointed.cpp").read_text()
    # Every RowProfile arithmetic operation, including determinant update and
    # pivot insertion, is literally unchanged. Only print takes an ostream.
    start = "struct Tail {"
    end = "    void print("
    assert frozen.split(start, 1)[1].split(end, 1)[0] == checkpointed.split(start, 1)[1].split(end, 1)[0]
    original_path = PACKAGE / "data/target-control-y3/attempt-001.stdout.json"
    new_directory = PACKAGE / "data/checkpoint-control-y3"
    receipt_path = new_directory / "attempt-001.json"
    receipt = json.loads(receipt_path.read_bytes())
    assert receipt["status"] == "validated_minor"
    assert receipt["registration_sha256"] == digest(registration_path)
    assert receipt["driver_sha256"] == digest(PACKAGE / "run_checkpointed.py")
    result_path = new_directory / receipt["stdout"]
    checkpoint_path = new_directory / receipt["checkpoint"]
    assert digest(result_path) == receipt["stdout_sha256"]
    assert digest(checkpoint_path) == receipt["checkpoint_sha256"]
    original = json.loads(original_path.read_bytes())
    result = json.loads(result_path.read_bytes())
    checkpoint = json.loads(checkpoint_path.read_bytes())
    assert {k: v for k, v in original.items() if k != "seconds"} == {k: v for k, v in result.items() if k != "seconds"}
    assert checkpoint["stage"] == "joint_complete"
    assert checkpoint["minor"] == result["outgoing_and_Cartan"]
    for key in ("prime", "seed", "length", "cochains", "sector"):
        assert checkpoint[key] == result[key]
    assert checkpoint["evaluated_rows"] == result["joint_rows"]
    independent = json.loads((PACKAGE / "review_streaming.json").read_bytes())
    native_minor = independent["literal_pilot_replay"]["outgoing_and_Cartan"]
    assert checkpoint["minor"]["det"] == native_minor["determinant_mod_prime"]
    return dict(schema="su3-checkpoint-focused-independent-review-v1",
                registration_sha256=digest(registration_path),
                original_driver_sha256=digest(PACKAGE / "streamed_cartan.cpp"),
                checkpoint_driver_sha256=digest(PACKAGE / "streamed_cartan_checkpointed.cpp"),
                unchanged_row_profile_arithmetic=True,
                all_final_fields_equal_except_seconds=True,
                checkpoint_equal_to_final_selected_minor=True,
                complete_source_dimension=result["cochains"],
                evaluated_rows=checkpoint["evaluated_rows"],
                rank=checkpoint["minor"]["rank"],
                determinant=checkpoint["minor"]["det"],
                independent_integer_minor_replay_sha256=digest(PACKAGE / "review_streaming.json"),
                checkpoint_sha256=digest(checkpoint_path), score_change=0)


if __name__ == "__main__":
    result = calculate()
    (PACKAGE / "review_checkpointed.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result))
