"""Freeze the already produced zero/positive controls; execute no equations."""
from pathlib import Path
import argparse
import hashlib
import json


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build():
    controls = []
    inputs = {}
    cases = (("known-zero", "modern-negative-attempt1.json", 0, None),
             ("known-positive", "modern-positive-attempt1.json", 1, 1672))
    for name, review_name, dimension, homogeneous in cases:
        directory = HERE / "controls/full-production-attempt1" / name
        review_path = ROOT / "algorithms/pro_budget_independent_20261209/controls" / review_name
        comparison = {"fortuitous_dimension": dimension, "literal_primitives": dimension}
        if homogeneous is not None:
            comparison["homogeneous_dimension"] = homogeneous
        controls.append({"name": name, "directory": directory.relative_to(ROOT).as_posix(),
                         "quotient_review": review_path.relative_to(ROOT).as_posix(),
                         "published_comparison": comparison})
        files = [directory / "pipeline-receipt.json", review_path,
                 directory / "source-identities/identity_packet.json.gz",
                 directory / "target-identities/identity_packet.json.gz",
                 directory / "quotient/quotient_packet.json.gz",
                 directory / "classical-representatives.json.gz"]
        if dimension:
            files.append(directory / "complete-formal-homogeneous-family.json.gz")
        inputs.update({path.relative_to(ROOT).as_posix(): digest(path) for path in files})
    positive_review = ROOT / controls[1]["quotient_review"]
    if digest(positive_review) != "fe702c9683bc92d275807dd6b32e036f12cc8be5855162e72fa626004e09eaf6":
        raise ValueError("The independently completed positive review changed.")
    source_names = {
        "algorithms/pro_budget_20261209/verify_pipeline_primitives.py",
        "algorithms/pro_budget_20261209/verify_pipeline_primitive_controls.py",
        "algorithms/pro_budget_20261209/register_primitive_review_controls.py",
        "algorithms/pro_budget_20261209/INDEPENDENT_KERNEL_PROOF.md",
        "algorithms/pro_budget_independent_20261209/full_identity_review_v2.py",
        "algorithms/discovery_identity_20261205/verify_quantum_inventory.py",
        "algorithms/discovery_identity_20261205/REVIEW_STABLE_REVERSAL.md",
        "algorithms/symplectic_independent_20261204/characters.py",
        "algorithms/native_solver_20261204/sp3_verify.py",
        "algorithms/native_solver_20261204/sp3_native.py",
    }
    positive = json.loads((ROOT / controls[1]["directory"] / "pipeline-receipt.json").read_text())
    source_names.update(name for name in positive["source_sha256"]
                        if name.startswith("algorithms/su3_independent_prime_20261118/runtime/"))
    sources = {}
    for name in sorted(source_names):
        if any(part in name.lower() for part in ("highly_innovative", "/isolated/", "/private/")):
            raise ValueError("A source leaves the public dependency allowlist.")
        sources[name] = digest(ROOT / name)
    old_registration = HERE / "FULL_PIPELINE_CONTROL_REGISTER.json"
    inputs[old_registration.relative_to(ROOT).as_posix()] = digest(old_registration)
    return {
        "schema": "complete-native-primitive-review-known-controls-v1",
        "scientific_base_commit": "18039d8a5d8ba91807a5bc9922ebef3dcf60e295",
        "scope": "Independent complete literal primitive and formal homogeneous-family checks on two already published classical controls.",
        "controls": controls, "prime": 1000003,
        "source_sha256": sources, "input_sha256": inputs,
        "thread_limits": {name: "1" for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS",
                         "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS")},
        "resource_limits": {"CPU_seconds": 1800, "wall_seconds": 1800,
                            "address_space_bytes": 17179869184, "numerical_library_threads": 1},
        "command": ["python3", "-B", "algorithms/pro_budget_20261209/verify_pipeline_primitive_controls.py",
                    "--registration", "algorithms/pro_budget_20261209/PRIMITIVE_REVIEW_CONTROL_REGISTER.json",
                    "--output", "algorithms/pro_budget_20261209/controls/primitive-review-attempt1"],
        "requirements": [
            "Authenticate every full identity, quotient and primitive packet and the completed independent quotient reviews.",
            "Recompute complete stable cochain and cohomology characters at every source length from zero through the declared length.",
            "Prove the complete formal homogeneous dimension by exact rank recurrence, independently of producer elimination.",
            "Reconstruct the entire original-coefficient homogeneous minor and evaluate its nonzero determinant independently.",
            "Check every full literal Q0 and raising equation for every homogeneous direction and every printed primitive.",
            "Preserve all attempts and failures; compare known outcome values only after independent verification."],
        "shared_dependencies": "The literal reviewer imports the public native definitions as a module dependency; its decisive canonicalizer, differential and raising maps do not call production equivalents. The cochain character and stable-cohomology character are separate independent implementations.",
        "publication_policy": "Publish this registration, all new review sources, and their exact source/input pins before the first control execution.",
        "new_unknown_window_disclosed": False, "Pro_budget_trial_claim": False,
        "novelty_claim": False, "quantum_lift_claim": False, "score_claim": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise FileExistsError("Preserve the earlier registration.")
    data = build()
    args.out.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"registration": str(args.out), "sha256": digest(args.out),
                      "source_files": len(data["source_sha256"]), "input_files": len(data["input_sha256"])}))
