"""Complete finite identity quotient without unnecessary positive primitives.

Every full identity polynomial is retained at both adjacent lengths. A
nonzero quotient is preserved; it is never replaced by an assumed zero.
"""
from pathlib import Path
import argparse
import json
import resource
import sys
import time
import traceback

from full_fortuity_pipeline import read_input, full_packet, digest, save
from full_fortuity_pipeline import identity_source, identity_quotient, ROOT


def run(input_path, output):
    data, output = read_input(input_path), Path(output)
    if output.exists() and any(output.iterdir()):
        raise FileExistsError("Preserve every previous complete or incomplete sector.")
    output.mkdir(parents=True, exist_ok=True)
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    stage = "source-identities"
    try:
        parameters = {"prime": data.get("prime", 1000003), "seed": data.get("seed", 41611),
            "extra_recipes": data.get("extra_port_recipes", 1024), "exact": True,
            "q_image": False, "leading": False, "decorated": True,
            "minimum_traces": 0, "projection_only": False}
        source = identity_source.build(data["rank"], tuple(data["weight"]), data["source_length"],
            output / "source-identities", **parameters)
        full_packet(source)
        stage = "target-identities"
        target = identity_source.build(data["rank"], tuple(data["weight"]), data["source_length"] + 1,
            output / "target-identities", **parameters)
        full_packet(target)
        stage = "complete-identity-quotient"
        quotient = identity_quotient.solve(output / "source-identities/identity_packet.json.gz",
            output / "target-identities/identity_packet.json.gz", output / "quotient", exact_positive=True)
        if quotient["receipt"].get("status") not in {"proved-zero", "proved-relation-quotient"}:
            raise identity_source.Unresolved("The complete exact quotient did not finish.")
        sources = {}
        for module in tuple(sys.modules.values()):
            filename = getattr(module, "__file__", None)
            if filename:
                path = Path(filename).resolve()
                if path.is_relative_to(ROOT) and path.suffix == ".py":
                    sources[str(path.relative_to(ROOT))] = digest(path)
        result = {"schema": "complete-full-identity-sector-v1", "passed": True,
            "group": "Sp", "rank": data["rank"], "weight": data["weight"],
            "source_length": data["source_length"],
            "fortuitous_dimension": quotient["receipt"]["fortuitous_dimension"],
            "complete_full_identity_coordinates": True,
            "source_identity_dimension": source["receipt"]["complete_highest_identity_dimension"],
            "target_identity_dimension": target["receipt"]["complete_highest_identity_dimension"],
            "input_sha256": digest(input_path), "source_sha256": sources,
            "quotient_packet_sha256": digest(output / "quotient/quotient_packet.json.gz"),
            "wall_ns": time.monotonic_ns() - started, "CPU_ns": time.process_time_ns() - cpu,
            "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
            "independent_full_review_required": True,
            "finite_cohomology_zero_requires_odd_length_stable_theorem_and_zero_quotient": True,
            "novelty_claim": False, "quantum_lift_claim": False,
            "Pro_budget_trial_claim": False, "score_claim": 0}
        save(output / "sector-receipt.json", result, data.get("maximum_artifact_bytes", 1073741824))
        return result
    except Exception as error:
        failure = {"schema": "complete-full-identity-sector-incomplete-v1", "passed": False,
            "status": "unknown", "stage": stage, "error_type": type(error).__name__,
            "error": str(error), "traceback": traceback.format_exc(),
            "input_sha256": digest(input_path), "wall_ns": time.monotonic_ns() - started,
            "CPU_ns": time.process_time_ns() - cpu, "score_claim": 0}
        (output / "incomplete.json").write_text(json.dumps(failure, indent=2, sort_keys=True) + "\n")
        raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.input, args.output)
    print(json.dumps({key: result[key] for key in ("passed", "fortuitous_dimension", "wall_ns")}))
