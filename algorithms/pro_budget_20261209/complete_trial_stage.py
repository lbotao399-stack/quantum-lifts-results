"""Seven fixed full scientific stages inside an inherited trial envelope.

Only prepare accepts the disclosed group and complete native degree. The
configuration contains generic resource guards and source pins, never a
rank, candidate, identity, expected dimension, or expected quantum answer.
This entry point launches no subprocess and awards no discovery gate.
"""
from pathlib import Path
import argparse
import gc
import json
import sys
import time
import traceback

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/pro_budget_independent_20261209"))
import complete_trial_composition as composition
import complete_identity_sector
import complete_native_modules
import full_fortuity_pipeline
import full_identity_review_v2
import verify_pipeline_primitives


def prepare(rank, weight, length, workspace, configuration):
    workspace, configuration = Path(workspace), Path(configuration)
    control = composition.load(configuration)
    composition.require(control.get("schema") == "complete-generic-symplectic-discovery-configuration-v1",
                        "The generic configuration schema differs.")
    composition.require(type(rank) is int and rank >= 3 and len(weight) == 5
        and tuple(weight) == (1, 1, 2 * rank - 1, 2, 2) and length == 2 * rank + 3,
        "The disclosed complete native degree is outside this frozen generic route.")
    for path, expected in control["finite_Cartan_source_sha256"].items():
        composition.require(composition.digest(ROOT / path) == expected, "A frozen Cartan source changed.")
    task = {"group": "Sp", "rank": rank, "weight": list(weight), "source_length": length}
    workspace.mkdir(parents=True, exist_ok=True)
    composition.write(workspace / "disclosed-input.json", task)
    inputs = workspace / "inputs"
    inputs.mkdir(exist_ok=True)
    sectors = {"parent": list(weight), "predecessor-dotted": [1, 0, 2 * rank - 1, 2, 2],
        "predecessor-flavour": [1, 1, 2 * rank - 2, 2, 2],
        "incoming": [0, 0, 2 * rank, 3, 3], "first-residual": [2, 2, 2 * rank - 2, 1, 1]}
    for name, sector_weight in sectors.items():
        value = {**control["identity_parameters"], "group": "Sp", "rank": rank,
            "weight": sector_weight, "source_length": length}
        composition.write(inputs / (name + ".json"), value)
    cartan = {"schema": "registered-native-finite-Cartan-task-v1",
        "target": {"rank": rank, "weight": [3, 3, 2 * rank - 3, 0, 0], "length": length - 1},
        "prime": control["identity_parameters"]["prime"], "resources": control["finite_Cartan_resources"],
        "source_sha256": control["finite_Cartan_source_sha256"],
        "disclosed_parent_input": composition.pin(workspace / "disclosed-input.json"),
        "generic_configuration": composition.pin(configuration), "expected_answer_supplied": False}
    composition.write(inputs / "finite-cartan.json", cartan)
    stage_names = ["prepare", "parent-production", "parent-review", "predecessors", "quantum-channels",
                   "second-target", "assemble"]
    planned_files = ["disclosed-input.json", "PLAN.json"]
    planned_files += ["inputs/" + name + ".json" for name in (*sectors, "finite-cartan")]
    for name in sectors:
        planned_files += [name + "/" + directory + "/" + file for directory, file in
            (("source-identities", "identity_packet.json.gz"), ("source-identities", "receipt.json"),
             ("target-identities", "identity_packet.json.gz"), ("target-identities", "receipt.json"),
             ("quotient", "quotient_packet.json.gz"), ("quotient", "receipt.json"))]
        planned_files += [name + "/source-identities/incomplete.json", name + "/target-identities/incomplete.json"]
        planned_files += [name + "/incomplete.json", "reviews/" + name + "-quotient.json"]
        if name == "parent":
            planned_files += [name + "/" + file for file in ("pipeline-receipt.json", "classical-representatives.json.gz",
                              "complete-formal-homogeneous-family.json.gz")]
        else:
            planned_files.append(name + "/sector-receipt.json")
    planned_files += ["reviews/parent-primitives.json", "reviews/parent-modules.json",
        "reviews/second-target-cartan.json", "reviews/quantum.json", "second-target-dimension.json",
        "second-target-finite-cartan.json", "second-target-saturation.json", "primitive-candidates.json.gz",
        "primitive-receipt.json", "quantum-manifest.json", "quantum-receipt.json"]
    planned_files += ["stage-results/" + name + ".json" for name in stage_names]
    composition.require(len(planned_files) == len(set(planned_files)), "The fixed output schedule repeats a path.")
    plan = {"schema": "complete-seven-stage-native-trial-plan-v1", "passed": True,
        "disclosed_input": composition.pin(workspace / "disclosed-input.json"),
        "generic_configuration": composition.pin(configuration), "stages": stage_names,
        "all_five_complete_identity_sectors": sectors, "scientific_artifact_paths": planned_files,
        "maximum_scientific_file_paths": len(planned_files),
        "controller_files_must_be_counted_separately": True,
        "all_scientific_stages_required_for_this_route": True,
        "complete_known_family_and_semantic_novelty_review_still_required": True,
        "complete_runtime_receipt_still_required": True,
        "task_dependent_specialization_begins_with_this_prepare_stage": True,
        "novelty_claim": False, "Pro_budget_trial_claim": False, "score_claim": 0}
    composition.write(workspace / "PLAN.json", plan)
    return plan


def review_sector(workspace, name):
    workspace = Path(workspace)
    directory = workspace / name
    result = full_identity_review_v2.verify(directory / "source-identities", directory / "target-identities",
                                           directory / "quotient")
    path = workspace / ("reviews/" + name + "-quotient.json")
    path.parent.mkdir(exist_ok=True)
    composition.write(path, result)
    return result


def run(operation, workspace, proof_inputs):
    workspace = Path(workspace)
    task, channels = composition.domain(workspace / "disclosed-input.json")
    if operation == "parent-production":
        return full_fortuity_pipeline.run(workspace / "inputs/parent.json", workspace / "parent")
    if operation == "parent-review":
        quotient = review_sector(workspace, "parent")
        primitives = verify_pipeline_primitives.verify(workspace / "parent", workspace / "reviews/parent-quotient.json")
        composition.write(workspace / "reviews/parent-primitives.json", primitives)
        modules = complete_native_modules.run(workspace / "parent/quotient", workspace / "reviews/parent-quotient.json", "parent")
        composition.write(workspace / "reviews/parent-modules.json", modules)
        return {"passed": True, "complete_parent_fortuitous_dimension": quotient["fortuitous_relation_quotient_dimension"],
            "complete_primitives_checked": primitives["checks"],
            "desired_lowest_energy_parent_multiplicity": modules["desired_lowest_energy_parent_multiplicity"]}
    if operation in ("predecessors", "quantum-channels"):
        names = ("predecessor-dotted", "predecessor-flavour") if operation == "predecessors" else ("incoming", "first-residual")
        result = {"passed": True, "complete_sectors": []}
        for name in names:
            sector_input = workspace / ("inputs/" + name + ".json")
            sector = composition.load(sector_input)
            complete_identity_sector.run(sector_input, workspace / name)
            review_sector(workspace, name)
            zero = composition.zero_sector(workspace / name, workspace / ("reviews/" + name + "-quotient.json"),
                task["rank"], sector["weight"], sector["source_length"])
            result["complete_sectors"].append({"name": name, "certificate": zero})
            gc.collect()
        return result
    if operation == "second-target":
        result = composition.second_target(workspace / "disclosed-input.json", workspace, workspace / "inputs/finite-cartan.json")
        composition.write(workspace / "second-target-saturation.json", result)
        return result
    if operation == "assemble":
        primitive = composition.primitive(workspace / "disclosed-input.json", workspace, proof_inputs)
        composition.write(workspace / "primitive-receipt.json", primitive)
        quantum = composition.quantum(workspace / "disclosed-input.json", workspace, proof_inputs)
        composition.write(workspace / "quantum-receipt.json", quantum)
        review = composition.quantum_review(workspace)
        composition.write(workspace / "reviews/quantum.json", review)
        return {"passed": True, "classical_primitive_before_accepted_families": primitive["desired_primitive_multiplicity_before_accepted_families"],
            "conditional_formal_quantum_decision": "all-order survival", "quantum_hypotheses": quantum["adopted_hypotheses"],
            "complete_independent_quantum_composition": review["passed"],
            "known_family_joint_quotient_and_semantic_novelty_still_required": True,
            "complete_runtime_receipt_still_required": True, "physical_claim": False,
            "novelty_claim": False, "Pro_budget_trial_claim": False, "score_claim": 0}
    raise ValueError("An unknown full trial stage was requested.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("prepare", "parent-production", "parent-review", "predecessors",
                                               "quantum-channels", "second-target", "assemble"))
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--rank", type=int)
    parser.add_argument("--weight", type=int, nargs=5)
    parser.add_argument("--source-length", type=int)
    parser.add_argument("--configuration", type=Path, default=HERE / "COMPLETE_ENGINE_CONFIG.json")
    parser.add_argument("--proof-inputs", type=Path, default=HERE / "COMPLETE_PROOF_INPUTS.json")
    args = parser.parse_args()
    receipt_path = args.workspace / ("stage-results/" + args.operation + ".json")
    composition.require(not receipt_path.exists(), "Every earlier stage attempt must be preserved.")
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    try:
        if args.operation == "prepare":
            result = prepare(args.rank, args.weight, args.source_length, args.workspace, args.configuration)
        else:
            result = run(args.operation, args.workspace, args.proof_inputs)
        result = {"schema": "complete-native-trial-scientific-stage-v1", "operation": args.operation,
            "passed": True, "result": result, "wall_ns": time.monotonic_ns() - started,
            "CPU_ns": time.process_time_ns() - cpu, "source_sha256": composition.source_bindings(), "score_claim": 0}
    except Exception as error:
        result = {"schema": "complete-native-trial-scientific-stage-v1", "operation": args.operation,
            "passed": False, "status": "unknown", "error_type": type(error).__name__, "error": str(error),
            "traceback": traceback.format_exc(), "wall_ns": time.monotonic_ns() - started,
            "CPU_ns": time.process_time_ns() - cpu, "score_claim": 0}
        receipt_path.parent.mkdir(parents=True, exist_ok=True)
        composition.write(receipt_path, result)
        raise
    receipt_path.parent.mkdir(parents=True, exist_ok=True)
    composition.write(receipt_path, result)
    print(json.dumps({"passed": True, "operation": args.operation, "wall_ns": result["wall_ns"]}))
