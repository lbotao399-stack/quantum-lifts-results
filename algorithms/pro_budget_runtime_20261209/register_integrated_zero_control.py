"""Freeze only source definitions and the previously published zero degree.

Historical receipts supply an import inventory during registration only.
Their numerical arrays and answer packets are never worker inputs.
"""
from pathlib import Path
import hashlib
import importlib.util
import json

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, value):
    if path.exists():
        raise FileExistsError("Preserve the previous registration: " + str(path))
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def register():
    origins = [ROOT / "algorithms/pro_budget_20261209/controls/full-production-attempt1/known-zero/pipeline-receipt.json",
               ROOT / "algorithms/pro_budget_independent_20261209/controls/modern-negative-attempt1.json"]
    names = set()
    for path in origins:
        receipt = json.loads(path.read_text())
        sources = receipt.get("source_sha256", receipt.get("source_files"))
        names.update(sources if isinstance(sources, dict) else (entry["path"] for entry in sources))
    names.discard("algorithms/pro_budget_20261209/run_known_pipeline_controls.py")
    paths = [HERE / "trial_runtime_bounded.py", HERE / "run_integrated_zero_control.py", Path(__file__).resolve(),
             ROOT / "algorithms/pro_budget_20261209/known-zero-input.json",
             ROOT / "algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync/trace_frame_bmn_rank_threadsafe_v1.cpp"]
    names.update(str(path.relative_to(ROOT)) for path in paths)
    forbidden = {"archive", "archives", "certificates", "controls", "private", "highly_innovative"}
    for name in names:
        assert not any(part.lower() in forbidden or "highly_innovative" in part.lower() for part in Path(name).parts)
        assert (ROOT / name).is_file(), name
    flint_root = Path(importlib.util.find_spec("flint").origin).resolve().parent
    dependencies = [flint_root]
    shared = flint_root.parent / "python_flint.libs"
    if shared.is_dir():
        dependencies.append(shared)
    manifest = {"schema": "bounded-known-zero-permitted-source-map-v1",
        "sources": {name: digest(ROOT / name) for name in sorted(names)},
        "dependency_roots": [str(path) for path in dependencies],
        "archived_answer_inputs": [], "new_unknown_window_disclosed": False,
        "scope": "Exact generic source closure and the old rank/degree input only; no archived coefficient or answer packet."}
    manifest_path = HERE / "INTEGRATED_ZERO_SOURCE_MANIFEST.json"
    write(manifest_path, manifest)
    input_path = ROOT / "algorithms/pro_budget_20261209/known-zero-input.json"
    registration = {"schema": "integrated-bounded-known-zero-control-registration-v1", "date": "2026-12-09",
        "runtime": "algorithms/pro_budget_runtime_20261209/trial_runtime_bounded.py",
        "producer": "algorithms/pro_budget_20261209/full_fortuity_pipeline.py",
        "independent_reviewer": "algorithms/pro_budget_independent_20261209/full_identity_review_v2.py",
        "source_manifest": {"path": str(manifest_path.relative_to(ROOT)), "sha256": digest(manifest_path)},
        "input": {"path": str(input_path.relative_to(ROOT)), "sha256": digest(input_path)},
        "known_domain": {"group": "Sp", "rank": 3, "weight": [3, 2, 3, 1, 0], "source_length": 8},
        "expected_producer": {"fortuitous_dimension": 0, "source_identity_dimension": 20,
                              "target_identity_dimension": 15, "literal_representatives": 0},
        "expected_independent_review": {"fortuitous_relation_quotient_dimension": 0,
            "source_highest_identity_dimension": 20, "target_highest_identity_dimension": 15,
            "source_identity_image_rank": 15, "joint_target_rank": 0},
        "historical_comparison_commit": "18039d8a5d8ba91807a5bc9922ebef3dcf60e295",
        "registration_inventory_origins_only": [{"path": str(path.relative_to(ROOT)), "sha256": digest(path)} for path in origins],
        "limits": {"wall_seconds": 3600, "cpu_seconds": 14400, "memory_mib": 16384,
                   "controller_memory_mib": 1024, "disk_mib": 10240,
                   "stage_wall_seconds": 600, "stage_CPU_seconds": 600},
        "fixed_commands": ["start", "run full_fortuity_pipeline.py on the known-zero input",
                           "run full_identity_review_v2.py on all freshly produced full packets", "finish"],
        "required_checks": ["Both workers accepted with empty input-policy logs and unchanged complete source map",
            "Every run_start reservation agrees with its final stage record",
            "Seccomp and hard address-space/CPU/file guards installed before worker release",
            "Both full identity packets and their complete quotient independently replayed",
            "Historical 20 and 15 identity dimensions and zero quotient reproduced",
            "Full final artifact hashes, strict workspace inventory, immutable final runtime record"],
        "publication_policy": "Publish the driver, builder, manifest, registration and control note before execution. Preserve any failed attempt. Do not change the bounded runtime to suppress a failure.",
        "new_unknown_window_disclosed": False, "Pro_budget_trial_claim": False, "score_claim": 0,
        "scope": "Actual old native worker integration check; no discovery, novelty, physical or score claim. Outer orchestration logs are separately retained and timed."}
    registration_path = HERE / "INTEGRATED_ZERO_CONTROL_REGISTER.json"
    write(registration_path, registration)
    print(json.dumps({"source_count": len(names), "source_manifest_sha256": digest(manifest_path),
                      "registration_sha256": digest(registration_path)}))


if __name__ == "__main__":
    register()
