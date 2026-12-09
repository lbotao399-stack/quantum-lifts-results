"""Old-input scheduling, complete quotient adapter and fail-closed controls."""
from pathlib import Path
import argparse
import json
import os
import resource
import signal
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def run(registration_path, output):
    import complete_trial_composition as composition
    import complete_trial_stage as driver
    import complete_identity_sector
    import full_identity_review_v2
    registration_path, output = Path(registration_path), Path(output)
    registration = composition.load(registration_path)
    for key in ("source_sha256", "input_sha256"):
        for path, expected in registration[key].items():
            composition.require(composition.digest(ROOT / path) == expected, "A registered old control changed.")
    composition.require(not output.exists(), "Preserve every old orchestration attempt.")
    output.mkdir(parents=True)
    limits = registration["resource_limits"]
    resource.setrlimit(resource.RLIMIT_AS, (limits["address_space_bytes"], limits["address_space_bytes"]))
    resource.setrlimit(resource.RLIMIT_CPU, (limits["CPU_seconds"], limits["CPU_seconds"]))
    os.sched_setaffinity(0, sorted(os.sched_getaffinity(0))[:limits["cores"]])

    def deadline(signum, frame):
        raise TimeoutError("The registered old orchestration-control wall limit was reached.")

    signal.signal(signal.SIGALRM, deadline)
    signal.setitimer(signal.ITIMER_REAL, limits["wall_seconds"])
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    result = {"schema": "complete-old-orchestration-controls-v1", "passed": False,
        "registration_sha256": composition.digest(registration_path), "rejected_incomplete_claims": [],
        "no_new_parent_identity_computation": True, "new_unknown_window_disclosed": False,
        "no_new_quantum_target_computation": True, "Pro_budget_trial_claim": False, "score_claim": 0}
    try:
        old = registration["old_prepare_degree"]
        plan = driver.prepare(old["rank"], old["weight"], old["source_length"], output / "old-schedule",
                              HERE / "COMPLETE_ENGINE_CONFIG.json")
        composition.require(plan["maximum_scientific_file_paths"] == registration["expected_scientific_paths"],
                            "The fixed scientific path count differs.")
        composition.require(plan["stages"] == registration["expected_stage_names"], "The fixed stage list differs.")
        composition.require(plan["all_five_complete_identity_sectors"] == registration["expected_old_sectors"],
                            "The complete old sector derivation differs.")
        result["fixed_schedule"] = plan
        zero_input = ROOT / registration["old_zero_input"]
        zero_output = output / "known-zero"
        produced = complete_identity_sector.run(zero_input, zero_output)
        composition.require(produced["source_identity_dimension"] == 20
            and produced["target_identity_dimension"] == 15 and produced["fortuitous_dimension"] == 0,
            "The complete old zero producer differs from its published result.")
        peer = full_identity_review_v2.verify(zero_output / "source-identities", zero_output / "target-identities",
                                             zero_output / "quotient")
        peer_path = output / "known-zero-review.json"
        composition.write(peer_path, peer)
        composition.complete_quotient(zero_output, peer_path, 3, (3, 2, 3, 1, 0), 8)
        positive = ROOT / registration["old_positive_directory"]
        positive_review = ROOT / registration["old_positive_review"]
        composition.complete_quotient(positive, positive_review, 3, (3, 3, 5, 0, 0), 9)

        def reject(name, function):
            try:
                function()
            except ValueError as error:
                result["rejected_incomplete_claims"].append({"name": name, "reason": str(error)})
            else:
                raise AssertionError("An incomplete claim was accepted: " + name)

        reject("even_length_zero_fortuity_is_not_finite_acyclicity", lambda: composition.zero_sector(
            zero_output, peer_path, 3, (3, 2, 3, 1, 0), 8))
        reject("positive_odd_quotient_is_not_finite_acyclicity", lambda: composition.zero_sector(
            positive, positive_review, 3, (3, 3, 5, 0, 0), 9))
        reject("complete_degree_mismatch", lambda: composition.complete_quotient(
            zero_output, peer_path, 3, (3, 3, 5, 0, 0), 9))
        altered = dict(peer)
        altered["reviewer_sha256"] = "0" * 64
        altered_path = output / "deliberately-invalid-review.json"
        composition.write(altered_path, altered)
        reject("wrong_independent_reviewer_hash", lambda: composition.complete_quotient(
            zero_output, altered_path, 3, (3, 2, 3, 1, 0), 8))
        composition.require([row["name"] for row in result["rejected_incomplete_claims"]]
            == registration["expected_rejections"], "A required fail-closed check is absent.")
        result.update(passed=True, fresh_complete_zero=produced,
            fresh_independent_zero=peer, positive_full_packet_binding_accepted=True,
            no_synthetic_success_certificate_used=True)
    except Exception as error:
        result.update(error_type=type(error).__name__, error=str(error))
        raise
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        result.update(wall_ns=time.monotonic_ns() - started, CPU_ns=time.process_time_ns() - cpu,
            peak_RSS_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
            source_sha256=composition.source_bindings())
        composition.write(output / "control-receipt.json", result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registration", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.registration, args.output)
    print(json.dumps({"passed": result["passed"], "wall_ns": result["wall_ns"],
                      "rejected_incomplete_claims": len(result["rejected_incomplete_claims"])}))
