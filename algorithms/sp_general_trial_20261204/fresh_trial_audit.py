#!/usr/bin/env python3
"""Authenticate public novelty/protocol inputs; perform no target calculation."""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/physics_rule_20261204"))
from inventory_review import load_authenticated


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save(name, value):
    path = HERE / name
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    return {"path": str(path.relative_to(ROOT)), "sha256": digest(path)}


def main():
    ledger = ROOT / "research-roadmap/claim-ledger"
    archive = json.loads((ledger / "ARTIFACTS.json").read_text())
    names = ["claims.json", "advertised-native-inputs.json", "inventory/manifest.json",
             "inventory/public_sources.json.gz"]
    claims, inputs, inventory, sources = [load_authenticated(name, archive) for name in names]
    wanted = {(7, 2, 2, 1, 1), (1, 1, 7, 2, 2)}
    hits = []

    def walk(value, pointer=""):
        if isinstance(value, dict):
            weight = value.get("native_weight")
            if isinstance(weight, list) and all(isinstance(x, int) for x in weight) and tuple(weight) in wanted:
                hits.append(pointer)
            for key, item in value.items():
                walk(item, pointer + "/" + key)
        elif isinstance(value, list):
            for i, item in enumerate(value):
                walk(item, pointer + "/" + str(i))

    walk(inputs)
    distinct = {row["sha256"]: row for row in sources.values()}
    patterns = [re.compile(r"(?<!\d)" + r"\s*[,;]\s*".join(map(str, weight)) + r"(?!\d)")
                for weight in wanted]
    text_hits = []
    for row in distinct.values():
        assert not any(x in row.get("path", row["id"]).lower() for x in ("highly_innovative", "/private/"))
        assert hashlib.sha256(row["text"].encode()).hexdigest() == row["sha256"]
        if any(pattern.search(row["text"]) for pattern in patterns):
            text_hits.append({"id": row["id"], "path": row.get("path"), "sha256": row["sha256"]})
    record_ids = sorted({int(pointer.split("/")[2]) for pointer in hits if pointer.startswith("/records/")})
    contexts = []
    for index in record_ids:
        row = inputs["records"][index]
        contexts.append({"index": index, "id": row["id"], "native_input": row["native_input"],
                         "uses": [{"claim_id": use["claim_id"], "group": use["stated_group_scope"]}
                                  for use in row["uses"]]})
    census = list(csv.DictReader((ROOT / "data/N4_SO_Sp_levels.csv").open()))
    partial = next(row for row in census if row["group"] == "Sp4" and row["j"] == "28")
    assert partial["sectors_done"] == "12" and partial["sectors_total"] == "116"
    assert partial["f"] == "0" and partial["h_computed"] == "442"
    lower = {
        "status": "public_search_eligibility_only_not_a_new_family_verdict",
        "target": {"group": "Sp(4)=USp(8)", "weight_dot_first": [1, 1, 7, 2, 2], "length": 11, "level": 28},
        "target_cohomology_or_quantum_computations": 0,
        "frozen_inventory_baseline": inventory["baseline"],
        "indexed_native_inputs": len(inputs["records"]), "distinct_public_texts": len(distinct),
        "matched_native_pointers": hits, "matched_record_contexts": contexts,
        "matched_public_texts": text_hits,
        "semantic_result": "Literal lower-weight occurrences are the old SO7/Sp3 quantum strip, and derived possible slots of the old fixed-weight rank window, not a supplied Sp4 positive class. The public supplement explicitly assigns its displayed lower-weight values to SO7 and Sp3. No accepted positive Sp4 seed at the proposed native input is identified in this frozen graph.",
        "partial_Sp4_census": {"row": partial, "source": "data/N4_SO_Sp_levels.csv",
                               "source_sha256": digest(ROOT / "data/N4_SO_Sp_levels.csv"),
                               "limitation": "No per-charge list accompanies these12 completed j28 sectors. This audit does not assert that the proposed lower block was never computed; the aggregate record supplies no positive seed or candidate for it."},
        "old_rank2_rank3_lineage": "The fixed Sp2 and Sp3 thresholds are known. Two numerical ranks do not constitute a proved all-rank construction, and a generic all-rank solver is not itself a family identification. An explicit common rank construction, spectator identification or descendant relation tying a future result to an accepted family disqualifies new-family credit; this must be reviewed on the actual result, not evaded by restricting the declared domain.",
        "lower_omega_relation": "Four positive odd linear substitutions have the charge shift from theta(7,2,2),dots(1,1) to theta(7,0,0),dots(3,3), at the same length. Whether they map a particular class nontrivially is uncomputed. If related, the two classes are one multiplet and cannot be counted as independent primitive families. No quantum Ward transport is assumed.",
        "input_sha256": {name: digest(ledger / name) for name in names},
        "previous_omega_audit": {"path": "algorithms/native_solver_20261204/sp4-pretrial-inventory.json",
                                 "sha256": digest(ROOT / "algorithms/native_solver_20261204/sp4-pretrial-inventory.json")},
        "audit_script_sha256": digest(Path(__file__)),
    }
    lower_ref = save("lower-target-inventory.json", lower)

    special = {
        "sp-rank-window": "The only proved all-rank Sp result fixes theta(5,0,0),dots(3,3),L9 and gives H=0 at rank>=4. It supplies no nonzero Sp4 family image in the proposed lower block.",
        "public-cartan-image-all-groups": "This is a localization/Cartan-image theorem, not an additional primitive seed. Its graviton products are in the complete formal-H image already included in the joint span.",
        "public-algorithms-dual-singlets-20261118-rank-four-readme-md": "The Sp4 results are complete terminal level30 blocks with injective Cartan restriction and the vanishing fifth gaugino power; the extra zero-Cartan classes and positive sources are SO9/SO8. No positive Sp4 seed at level<=28 is supplied. Terminal graviton classes are already formal and the level30 states cannot be positive descendants of a level28 state.",
        "public-algorithms-dual-singlets-20261118-su2-one-second-jet-readme-md": "The all-rank USp assertion is terminal first-jet Cartan injectivity; the one-second-jet proof is restricted to SU2. It supplies no new primitive Sp4 family. No SU2 calculation is run.",
        "public-supplement-supplement-tex": "All explicit Sp threshold rows are fixed Sp2/Sp3. The broader group label does not turn them into an all-rank construction. The explicit lower-weight quantum strip is SO7/Sp3, not Sp4.",
        "public-readme-md": "The aggregate Sp4 census has no positive fortuitous seed. The partial j28 row is retained without inferring missing charge-specific answers.",
        "np-so9-sp4-frame-bound": "This historical comparison gives a zero forced-lift lower bound only through level19; it is not an explicit Sp4 cohomology family.",
    }
    decisions = []
    for row in claims["claims"]:
        group = json.dumps(row.get("group", ""))
        if "Sp" not in group and "symplectic" not in group.lower():
            continue
        decision = special.get(row["id"], "The stated constructive/quantum domain is a different fixed group or rank (principally Sp2/Sp3), or an index/control statement. No source cited here supplies a native Sp4 family image at the proposed lower charges. Existing same-group formal classes, proper products and positive descendants are included independently by the complete joint-span engine.")
        decisions.append({"claim_id": row["id"], "stated_group": row["group"],
                          "scope": row.get("scope", {}), "decision": decision,
                          "immutable_references": row.get("certificate", [])})
    coverage = {
        "schema": "reviewed-public-family-input-v1",
        "group": "Sp", "rank": 4, "weight_dot_first": [1, 1, 7, 2, 2], "length": 11,
        "frozen_inventory_baseline": inventory["baseline"],
        "inventory_inputs": lower["input_sha256"], "lower_target_inventory": lower_ref,
        "same_group_additional_known_nonformal_images": [],
        "complete_formal_image_required": True, "all_proper_products_required": True,
        "all_positive_descendants_required": True,
        "symplectic_claims_reviewed": decisions,
        "other_group_rule": "A class in a nonisomorphic gauge group is not a native Sp4 cochain. No cross-group transport is inferred. Any explicit accepted transport/construction found to contain a future candidate must be added and the quotient/novelty review recomputed.",
        "lineage_decision_deferred_until_candidate": True,
        "limitation": "This declares the additional known native images in the reviewed frozen domain; an empty list is not an award of C04. Full closure/nonexactness/fortuity/products/descendants and actual-candidate family identification remain mandatory. A later proved identification reopens the gate.",
        "novelty_claim": False,
    }
    coverage_ref = save("frozen-family-coverage.json", coverage)
    protocol = ROOT / "research-roadmap/history/retired-2026-12-04/focused/README.md"
    audit = {
        "status": "conditionally_admissible_fresh_attempt_not_yet_registered_or_executed",
        "scientific_points_awarded": 0, "target_computations_performed_by_this_audit": 0,
        "source_tests_sha256": digest(ROOT / "research-roadmap/unified/source-tests.json"),
        "immutable_source_protocol": {"commit": "cde4e5b59cc3a3af8224fe38805447a410c0d26a",
            "path": "research-roadmap/lbt-gpt-benchmark/README.md", "local_historical_copy_sha256": digest(protocol)},
        "novelty_audit": lower_ref, "family_coverage": coverage_ref,
        "B06_prerequisites": ["F-B03 already met on concurrent main; no duplicate point", "F-C04 must independently pass for the discovered seed"],
        "fresh_attempt_rule": "The frozen protocol explicitly permits a later fresh B06 attempt. Earlier interrupted, failed, unbounded or over-budget work remains in history. A later run cannot reuse case-specific outputs from an earlier attempt.",
        "preparation_boundary": "Reusable, charge-generic code and dependencies may be frozen before a fresh attempt, including code tested only on known controls. Record that the proposed Sp4 charges had already been discussed. No target-specific basis, map, relation, rank, candidate, dual or correction is imported; symbolic task specializations and charge lists are regenerated after the fresh disclosure. This audit is planning/provenance, not a timed-result receipt.",
        "required_limits": {"elapsed_seconds": 3600, "aggregate_CPU_seconds": 14400,
            "available_CPU_cores": 4, "aggregate_memory_bytes": 17179869184,
            "workspace_generated_data_bytes": 10737418240,
            "external_cluster_GPU_or_remote_math_solver": False},
        "required_accounting": ["Freeze engine, dependencies, allowed source-only inputs, complete charge/search window and certificate checker before disclosure.",
            "Use an empty isolated task workspace with enforced CPU and aggregate-memory limits; record whole-runtime CPU, wall, memory and disk including subprocesses.",
            "All task-specific generation, source/correction construction, retries, code edits and decisive verification count, including every participating agent's tool work.",
            "Record model/version as actually exposed, tool timestamps, prompts, human interventions and usage data when available; do not invent unavailable fields.",
            "No archived target data and no external target computation. Any later CI replay supplements correctness but cannot replace local verified output inside the trial budget.",
            "Keep every failed attempt. A finite-page survival result without an exhaustive cutoff does not pass."],
        "classical_scope": "Complete native full-weight complexes and their highest-weight inclusion, all finite relations, one joint span of formal image/proper products/eleven positive descendants/known family images. The exact quotient is rank[joint,highest]-rank[joint], with explicit primal and native dual certificates.",
        "proper_factor_reduction": "At total length2N+3, the first adjoint identity degree2N+2 makes every factor of length<=2N exactly formal in cohomology. All products of such factors are in the target formal image. Only2+(2N+1) remains, over every charge/parity split; the large factor with excess0 is also formal. Excess1/2 large factors must be fully computed or separately proved.",
        "quantum_scope": "Retain all outgoing correction parameters and every charge-allowed incoming source. A first nonzero induced differential or a formal all-order survival proof is required. Bare kernel absence does not remove induced higher differentials; no quantum odd-Ward shortcut is used.",
        "growing_family_B08": {"status": "admissible_proposal_only_no_algorithmic_claim",
            "family": "Sp(N), N>=3; dot-first weight(3,3,2N-1,0,0); length2N+3",
            "panel_member": "N3 known omega complete quotient",
            "potential_harder_members": [4, 5],
            "original_reference_rule": "Inventory and adapt every applicable original complete algorithm, including original formal-image-basis reductions and analytic theorems. The fixed-weight Sp4-zero theorem does not solve this growing-weight family. No artificial dense-output requirement may exclude a valid original quotient solver.",
            "output_contract": "Exact factored native polynomials/straight-line circuits and exact coefficient oracles are permitted representations when they certify the full same quotient, explicit representative and detector. A scalar answer or unsupported oracle is insufficient. Include construction, coefficient bits, arithmetic and decisive verification in the complexity comparison.",
            "remaining_proofs": ["Complete correctly signed SFT identity generators and their dependencies", "Exact formal-image intersection or the complete longer identity complex and its formal-cohomology map", "Every omitted Casimir module component proved unable to affect the required intersection", "Independent full primal/dual verification with polynomial bit-cost", "Exact work count/lower bound for the fixed valid original and new upper bound with ratio tending to zero", "Prospectively registered complete N3,N4,N5 outputs with identical requirements"],
            "family_novelty_separate": "An algorithmic reduction does not imply a new family. An actual common construction identifying N4 with an old Sp2/Sp3 seed defeats C04 even if B08 later passes."},
        "generic_check_files": [{"path": str((HERE / name).relative_to(ROOT)), "sha256": digest(HERE / name)}
                                for name in ["descendants.py", "verify_descendants.py", "DESCENDANTS.md",
                                             "generic-descendants-check.json", "primitive_verify.py", "generic-primitive-check.json"]],
        "audit_script_sha256": digest(Path(__file__)),
    }
    saved = save("fresh-trial-audit.json", audit)
    print(json.dumps({"status": audit["status"], "points": 0, "lower_weight_matches": len(hits),
                      "symplectic_claims_reviewed": len(decisions), "saved": saved}, sort_keys=True))


if __name__ == "__main__":
    main()
