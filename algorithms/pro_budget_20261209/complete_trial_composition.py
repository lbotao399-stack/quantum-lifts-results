"""Compose complete parent, descendant and quantum certificates.

No unseen task is embedded. Every domain comes from the disclosed complete
parent input. A nonzero precursor or unsaturated finite Cartan rank leaves
this route unresolved; no projected replacement is admitted.
"""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import resource
import sys
import time

from flint import fmpq_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/discovery_identity_20261205"))
import quantum_inventory
import quantum_survival
import quantum_target_dimension
import finite_cartan_task
import verify_finite_cartan_task
import verify_quantum_survival
import complete_native_modules
from full_fortuity_pipeline import read_input, save
from sp3_verify import q_literal, raising_literal


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    path = Path(path)
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_text())


def pin(path):
    path = Path(path).resolve()
    require(path.is_relative_to(ROOT), "A composed input must be an authenticated repository artifact.")
    return {"path": str(path.relative_to(ROOT)), "sha256": digest(path)}


def write(path, result):
    return save(Path(path), result, 67108864)


def domain(input_path):
    task = read_input(input_path)
    channels = quantum_inventory.quantum_channels(task["rank"])
    parent = channels["parent"]
    require(tuple(task["weight"]) == tuple(parent["weight"])
        and task["source_length"] == parent["length"],
        "The complete input lies outside the uniform direct-parent route.")
    return task, channels


def authenticate_sources(record):
    sources = record.get("source_files", record.get("source_sha256", {}))
    require(bool(sources), "A computed receipt has no source bindings.")
    entries = sources if isinstance(sources, list) else [
        {"path": path, "sha256": value} for path, value in sources.items()]
    for entry in entries:
        require(digest(ROOT / entry["path"]) == entry["sha256"],
                "A composed proof implementation changed: " + entry["path"])


def source_bindings():
    paths = {Path(__file__).resolve()}
    for module in tuple(sys.modules.values()):
        filename = getattr(module, "__file__", None)
        if filename:
            path = Path(filename).resolve()
            if path.is_relative_to(ROOT) and path.suffix == ".py":
                paths.add(path)
    return {str(path.relative_to(ROOT)): digest(path) for path in sorted(paths)}


def complete_quotient(directory, review_path, rank, weight, length):
    directory, review_path = Path(directory), Path(review_path)
    receipt, review = load(directory / "quotient/receipt.json"), load(review_path)
    for record in (receipt, review):
        require(record["rank"] == rank and tuple(record["weight"]) == tuple(weight)
            and record["source_length"] == length, "A complete quotient domain differs.")
    require(review.get("schema") == "independent-complete-identity-quotient-review-v2"
        and review.get("passed") is True
        and review.get("complete_even_highest_weight_sector_all_fermion_degrees") is True,
        "A complete independent finite quotient is required.")
    require(not review.get("authenticated_historical_full_schema_inputs"),
        "A fresh complete trial cannot import a historical packet exception.")
    require(review.get("reviewer_sha256") == digest(ROOT / "algorithms/pro_budget_independent_20261209/full_identity_review_v2.py")
        and review.get("literal_kernel_sha256") == digest(ROOT / "algorithms/native_solver_20261204/sp3_verify.py"),
        "The complete quotient review uses a different exact independent implementation.")
    for key, path in (("source", directory / "source-identities/identity_packet.json.gz"),
                      ("target", directory / "target-identities/identity_packet.json.gz"),
                      ("quotient", directory / "quotient/quotient_packet.json.gz")):
        require(digest(path) == review["packet_sha256"][key], "A full quotient input binding differs.")
    require(receipt["packet_sha256"] == review["packet_sha256"]["quotient"]
        and receipt["source_packet_sha256"] == review["packet_sha256"]["source"]
        and receipt["target_packet_sha256"] == review["packet_sha256"]["target"]
        and receipt["fortuitous_dimension"] == review["fortuitous_relation_quotient_dimension"],
        "The complete quotient result differs from its independent review.")
    authenticate_sources(review)
    return receipt, review


def zero_sector(directory, review_path, rank, weight, length):
    receipt, review = complete_quotient(directory, review_path, rank, weight, length)
    return quantum_survival.validate_zero_quotient(receipt, review, rank,
        {"weight": list(weight), "length": length})


def combine(polynomials, coefficients):
    result = Counter()
    for polynomial, coefficient in zip(polynomials, coefficients):
        for word, value in polynomial.items():
            result[word] += coefficient * value
    return {word: value for word, value in result.items() if value}


def primitive(input_path, workspace, proof_inputs):
    task, channels = domain(input_path)
    rank, length = task["rank"], task["source_length"]
    workspace, proof_inputs = Path(workspace), Path(proof_inputs)
    proofs = load(proof_inputs)
    for name in ("first_identity_module", "stable_reversal_and_Cartan", "direct_parent_modules"):
        entry = proofs["proofs"][name]
        require(digest(ROOT / entry["path"]) == entry["sha256"], "A uniform primitive proof changed.")
    parent = workspace / "parent"
    review_path = workspace / "reviews/parent-quotient.json"
    receipt, review = complete_quotient(parent, review_path, rank, task["weight"], length)
    require(receipt["fortuitous_dimension"] > 0, "The complete parent has no fortuitous class.")
    pipeline = load(parent / "pipeline-receipt.json")
    literal_review_path = workspace / "reviews/parent-primitives.json"
    literal_review = load(literal_review_path)
    require(literal_review.get("schema") == "independent-complete-native-primitives-and-homogeneous-family-v1"
        and literal_review.get("passed") is True
        and literal_review.get("all_literal_primitive_and_homogeneous_equations_checked") is True
        and literal_review.get("complete_formal_kernel_dimension_independently_recomputed") is True,
        "The full parent primitives and every formal homogeneous direction need independent review.")
    require(literal_review["pipeline_receipt_sha256"] == digest(parent / "pipeline-receipt.json")
        and literal_review["complete_quotient_review_sha256"] == digest(review_path)
        and literal_review["fortuitous_dimension"] == receipt["fortuitous_dimension"],
        "The literal primitive review is not bound to the complete parent.")
    authenticate_sources(literal_review)
    for name, expected in pipeline["artifacts"].items():
        require(Path(name).name == name and digest(parent / name) == expected["sha256"],
                "A complete parent primitive artifact changed.")
    module_path = workspace / "reviews/parent-modules.json"
    modules = load(module_path)
    require(modules.get("schema") == "complete-native-covariant-module-certificate-v1"
        and modules.get("passed") is True and modules.get("role") == "parent"
        and modules.get("rank") == rank and tuple(modules.get("weight", [])) == tuple(task["weight"])
        and modules.get("source_length") == length,
        "The complete direct-parent module certificate has the wrong domain.")
    require(modules["quotient_packet_sha256"] == receipt["packet_sha256"]
        and modules["independent_quotient_review_sha256"] == digest(review_path)
        and modules["all_complete_eigenspaces_retained"] is True
        and modules["independent_six_pair_Casimir_equal_coefficientwise"] is True
        and modules["complete_classical_dimension"] == receipt["fortuitous_dimension"],
        "A complete module input or eigenspace is missing.")
    authenticate_sources(modules)
    expected_diagram = [4, 4] + [1] * (2 * rank - 3)
    desired = [entry for entry in modules["all_possible_modules"]
               if entry["coordinate_diagram"] == expected_diagram]
    require(len(desired) == 1 and desired[0]["complete_multiplicity"] > 0
        and modules["parent_positive_linear_descendants_excluded"] is True,
        "The complete quotient does not establish a lowest-energy parent module.")
    predecessors, predecessor_inputs = [], []
    for name, weight in (("predecessor-dotted", (1, 0, 2 * rank - 1, 2, 2)),
                         ("predecessor-flavour", (1, 1, 2 * rank - 2, 2, 2))):
        result = zero_sector(workspace / name, workspace / ("reviews/" + name + "-quotient.json"),
                             rank, weight, length)
        predecessors.append({"name": name, "complete_zero_certificate": result})
        predecessor_inputs.extend(workspace / name / suffix for suffix in (
            "quotient/receipt.json", "source-identities/identity_packet.json.gz",
            "target-identities/identity_packet.json.gz", "quotient/quotient_packet.json.gz"))
        predecessor_inputs.append(workspace / ("reviews/" + name + "-quotient.json"))
    representatives = load(parent / "classical-representatives.json.gz")
    polynomials = [complete_native_modules.decode(entry["native_primitive"]) for entry in representatives]
    relations = [complete_native_modules.decode(entry["native_relation"]) for entry in representatives]
    detectors = [complete_native_modules.decode(entry["complete_relation_detector"]) for entry in representatives]
    all_recipes = [(entry["coordinate_diagram"], recipe) for entry in modules["all_possible_modules"]
                   for recipe in entry["quotient_basis_recipes"]]
    require(len(all_recipes) == len(representatives), "The complete module basis lost a quotient direction.")
    basis = fmpq_mat([recipe for diagram, recipe in all_recipes])
    inverse = basis.inv()
    candidates = []
    for module_index, (diagram, recipe) in enumerate(all_recipes):
        if diagram != expected_diagram:
            continue
        require(len(recipe) == len(representatives) and any(recipe), "A full parent module recipe is invalid.")
        polynomial, relation = combine(polynomials, recipe), combine(relations, recipe)
        require(q_literal(polynomial) == relation and all(not raising_literal(polynomial, axis) for axis in (1, 2, 3)),
                "The explicit complete module representative fails a literal equation.")
        dual_recipe = [Fraction(str(inverse[index, module_index])) for index in range(len(representatives))]
        detector = combine(detectors, dual_recipe)
        require([sum(Fraction(coefficient) * value for coefficient, value in zip(other, dual_recipe))
                 for other_diagram, other in all_recipes]
                == [int(index == module_index) for index in range(len(all_recipes))],
                "The full dual does not annihilate every other module direction.")
        require(sum((value * detector.get(word, 0) for word, value in relation.items()), Fraction(0)) == 1,
                "The complete parent fortuity pairing is not the exact unit.")
        candidates.append({"full_quotient_recipe": recipe,
            "full_quotient_dual_recipe": [str(value) for value in dual_recipe],
            "native_representative": complete_native_modules.encode(polynomial),
            "full_identity_defect": complete_native_modules.encode(relation),
            "full_fortuity_detector": complete_native_modules.encode(detector),
            "exact_pairing": "1", "all_original_homogeneous_freedom_retained_in":
                pin(parent / "complete-formal-homogeneous-family.json.gz")})
    candidate_path = workspace / "primitive-candidates.json.gz"
    candidate_pin = save(candidate_path, candidates, 1073741824)
    return {"schema": "complete-direct-parent-product-descendant-quotient-v1", "passed": True,
        "group": "Sp", "rank": rank, "weight": task["weight"], "source_length": length,
        "full_parent_fortuitous_dimension": receipt["fortuitous_dimension"],
        "desired_primitive_multiplicity_before_accepted_families": len(candidates),
        "complete_parent_coordinate_diagram": expected_diagram, "all_six_modules_preserved": True,
        "proper_product_span_is_stable": True,
        "complete_positive_linear_descendants_excluded_in_desired_module": True,
        "all_translation_predecessors": predecessors,
        "joint_proper_product_and_positive_descendant_span_annihilated": True,
        "candidate_artifact": {"path": pin(candidate_path)["path"], **candidate_pin},
        "complete_other_module_dual_pairings_zero": True,
        "source_sha256": source_bindings(),
        "input_sha256": {str(path.resolve().relative_to(ROOT)): digest(path) for path in
            [Path(input_path), proof_inputs, parent / "pipeline-receipt.json", review_path,
             literal_review_path, module_path, parent / "source-identities/identity_packet.json.gz",
             parent / "target-identities/identity_packet.json.gz", parent / "quotient/quotient_packet.json.gz",
             parent / "classical-representatives.json.gz", parent / "complete-formal-homogeneous-family.json.gz"]
             + predecessor_inputs},
        "known_family_joint_quotient_not_yet_certified": True, "novelty_claim": False,
        "quantum_lift_claim": False, "Pro_budget_trial_claim": False, "score_claim": 0}


def second_target(input_path, workspace, cartan_registration):
    task, channels = domain(input_path)
    workspace = Path(workspace)
    registration = load(cartan_registration)
    expected = channels["outgoing_residuals"][1]
    require(registration["target"]["rank"] == task["rank"]
        and tuple(registration["target"]["weight"]) == tuple(expected["weight"])
        and registration["target"]["length"] == expected["length"],
        "The complete finite Cartan target differs from the disclosed parent.")
    dimension = quantum_target_dimension.second_target_dimension(task["rank"])
    dimension["passed"] = True
    write(workspace / "second-target-dimension.json", dimension)
    certificate_path = workspace / "second-target-finite-cartan.json"
    certificate = finite_cartan_task.run(cartan_registration, certificate_path)
    review = verify_finite_cartan_task.run(certificate_path, cartan_registration)
    review_path = workspace / "reviews/second-target-cartan.json"
    review_path.parent.mkdir(parents=True, exist_ok=True)
    write(review_path, review)
    result = quantum_survival.validate_second_target(dimension, certificate, review,
        digest(certificate_path), task["rank"], expected)
    result.update(passed=True, source_sha256=source_bindings(),
        dimension_certificate=pin(workspace / "second-target-dimension.json"),
        finite_Cartan_certificate=pin(certificate_path), independent_review=pin(review_path))
    return result


def quantum(input_path, workspace, proof_inputs):
    task, channels = domain(input_path)
    workspace, proof_inputs = Path(workspace), Path(proof_inputs)
    proof = load(proof_inputs)
    manifest = {"schema": "two-order-symplectic-quantum-survival-input-v1", "rank": task["rank"],
        "adopted_hypotheses": proof["adopted_hypotheses"],
        "proofs": {name: proof["proofs"][name] for name in
            ("stable_reversal_and_Cartan", "first_identity_module", "quantum_scope", "manuscript_audit")},
        "zero_channels": {}, "second_target": {}}
    for name, role, target in (("incoming", "incoming", channels["incoming_sources"][0]),
        ("first-residual", "first_outgoing", channels["outgoing_residuals"][0])):
        directory = workspace / name
        review_path = workspace / ("reviews/" + name + "-quotient.json")
        zero_sector(directory, review_path, task["rank"], target["weight"], target["length"])
        manifest["zero_channels"][role] = {"kind": "complete-identity-quotient",
            "receipt": pin(directory / "quotient/receipt.json"),
            "independent_review": pin(review_path), "packet": pin(directory / "quotient/quotient_packet.json.gz")}
    manifest["second_target"] = {"dimension": pin(workspace / "second-target-dimension.json"),
        "finite_Cartan": pin(workspace / "second-target-finite-cartan.json"),
        "independent_review": pin(workspace / "reviews/second-target-cartan.json")}
    manifest_path = workspace / "quantum-manifest.json"
    write(manifest_path, manifest)
    result = quantum_survival.assemble(manifest)
    result["source_sha256"].update(source_bindings())
    result["manifest_sha256"] = digest(manifest_path)
    result["no_new_projection_operation"] = True
    result["historical_hypothesis_field_meaning"] = (
        "The inherited equivariance field retains its original schema name. Every new source uses all raising equations; no projector is applied.")
    return result


def quantum_review(workspace):
    workspace = Path(workspace)
    result = verify_quantum_survival.run(workspace / "quantum-manifest.json", workspace / "quantum-receipt.json")
    result["source_sha256"].update(source_bindings())
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("primitive", "second-target", "quantum", "quantum-review"))
    parser.add_argument("--input", type=Path)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--proof-inputs", type=Path)
    parser.add_argument("--cartan-registration", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "Preserve all earlier composition attempts.")
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    try:
        if args.operation == "primitive":
            result = primitive(args.input, args.workspace, args.proof_inputs)
        elif args.operation == "second-target":
            result = second_target(args.input, args.workspace, args.cartan_registration)
        elif args.operation == "quantum":
            result = quantum(args.input, args.workspace, args.proof_inputs)
        else:
            result = quantum_review(args.workspace)
        result.update(source_sha256=source_bindings(), wall_ns=time.monotonic_ns() - started, CPU_ns=time.process_time_ns() - cpu,
            peak_RSS_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024)
    except Exception as error:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        write(args.out, {"passed": False, "status": "unknown", "error_type": type(error).__name__,
            "error": str(error), "operation": args.operation, "wall_ns": time.monotonic_ns() - started,
            "CPU_ns": time.process_time_ns() - cpu, "score_claim": 0})
        raise
    args.out.parent.mkdir(parents=True, exist_ok=True)
    write(args.out, result)
    print(json.dumps({"passed": result.get("passed", True), "operation": args.operation,
                      "wall_ns": result["wall_ns"]}))
