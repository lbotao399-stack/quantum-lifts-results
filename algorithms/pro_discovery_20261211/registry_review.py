"""Authenticate and summarize the frozen PUBLIC family registry, without target calculations."""

import argparse
from collections import Counter
import hashlib
import json
import lzma
from pathlib import Path
import re
import subprocess


BASELINE = "d6ac4814ca39420459faee1a7ed07fa4c5fe7871"
EVIDENCE = "2c179ab782dbd396d787e58889e9898ae41a17bd"
MANIFEST_BLOB = "7555cf1cc9e02c5504e5464510cfab2f6934f912"
READ_FILES = (
    "claims.json",
    "advertised-native-inputs.json",
    "inventory/manifest.json",
)

# These are semantic classifications of the fixed public records, not a
# keyword filter applied to an evolving ledger. Every record must be assigned.
GENERAL_CLAIM_METHODS = set("""
historical-n4-campaign-totals-20261118
np-index-n4-fourier-positivity np-index-n4-nonscalar-image np-index-n4-konishi
all-loop-fan-and-spider-kernel-taylor all-loop-formal-supercharge
all-loop-quantum-master-nilpotency all-loop-marked-product-ring
all-loop-normal-ordering-comparison all-loop-cubic-product-forest-kernels
all-loop-successive-obstruction-transfer all-loop-classical-letter-comparison
public-cartan-image-all-groups
public-reviews-independent-g2-and-r007-excess-two-ward-readme-md
public-notes-gram-determinants-commuting-schemes-tex
np-cartan-image-discriminant-theorem np-neutral-cluster-trace-criterion
public-algorithms-su3-j30-classical-ranks-instanton-probe-flavour-modes-md
public-algorithms-dual-singlets-20261118-su2-one-second-jet-readme-md
""".split())
STABLE_CLAIMS = set("""
np-index-n4-scalar-detector np-index-n4-total-descendants
all-loop-multigraviton-closure
public-algorithms-dual-singlets-20261118-unitary-readme-md
""".split())
UMBRELLA_CLAIMS = {
    "public-supplement-supplement-tex", "public-readme-md"
}
EVIDENCE_METHODS = set("""
conventions discussion coupled_solver distributed_maps portable_replay
np_open np_physics konishi optimization chaos_paper fortuity_paper
complete_claim_ledger public_verification_v2 public_clean_ci
common_native_format_20261204 common_native_engine_20261204
native_progress_review_20261204 complete_common_certificates_20261204
autonomous_complete_panel_20261204 complete_native_matrix_engine_20261204
concurrent_physics_reaudit_20261204 complete_integration_review_20261204
native_solver_supplement_20261204 native_solver_independent_review_20261204
physical_diagnostic_20261204 physical_diagnostic_review_20261204
chaos_calibration_20261204 chaos_calibration_review_20261204
chaos_calibration_20261211 chaos_calibration_review_20261211
two_impurity_paired_cpu su_native_displaced_fans_20261205
physical_konishi_probe_20261208
""".split())
EVIDENCE_STABLE = set("""
scalar_singlet_rule_20261204 scalar_predictions_trial2_20261204
scalar_singlet_mechanism_20261204 su6_fifth_native_20261205
""".split())
EVIDENCE_SU3 = set("""
generator_count r007_all_order f1_tower explicit_su3_generator
su3_nine_survival
""".split())
EVIDENCE_SU34 = set("""
candidate_free_charge_fibres_20261205
nine_slot_ward_and_narrow_unitary_targets
""".split())


def semantic_rules(claims, evidence):
    """Complete conservative classifications for unitary colour counts >=5."""
    rules = []

    def add(source, identifier, kind, proof, **fields):
        rules.append(dict(ids=[source + ":" + identifier], kind=kind,
                          proof=proof, **fields))

    for row in claims:
        key = row["id"]
        if key in GENERAL_CLAIM_METHODS:
            add("claim", key, "non_family",
                "This statement supplies a differential, comparison, detector, "
                "bound, historical aggregate or physical condition; it does not "
                "construct an additional primitive family. Its full charges, "
                "proposition and scope are retained in all_claim_metadata.")
        elif key in STABLE_CLAIMS:
            add("claim", key, "stable",
                "The constructed operators are scalar/graviton traces or their "
                "products and Taylor/translation descendants, defined before "
                "finite-colour identities. Any pure-dotted negative component "
                "is a stable boundary by STABLE_PURE_DOTTED_PROOF.md.")
        elif key in UMBRELLA_CLAIMS:
            add("claim", key, "non_family",
                "Umbrella publication: every named construction, historical "
                "frontier and uniform domain is separately canonicalized in "
                "the complete 247-claim ledger. This duplicate source is not "
                "an additional constructor; the individual rules remain active.",
                refers_to="all other canonical claim rules")
        elif key.startswith("historical-frontier-su"):
            colour = int(key.removeprefix("historical-frontier-su"))
            # Include even the documented partial endpoint, never just the
            # inclusive fully completed level.
            maximum = {2: 40, 3: 34, 4: 28, 5: 30, 6: 31, 7: 32,
                       8: 33, 9: 35, 10: 36, 11: 36, 12: 36,
                       13: 36, 14: 36, 15: 36}[colour]
            add("claim", key, "bounded_census",
                "Use the largest reported endpoint including partial levels. "
                "Any Taylor diagram with a purely two-even-direction component "
                "has at most two rows and at most six odd-flavour boxes. Every "
                "same-degree Taylor component has physical level >=3*q-6. "
                "Only strict separation by that lower bound excludes this "
                "census. Degree-raising descendants require the complete "
                "translation-parent certificate; otherwise fail closed.",
                colours=[colour], maximum_physical_level=maximum,
                minimum_Taylor_component_level_formula="3*total_degree-6",
                descendants_require_complete_parent_certificate=True)
        elif key == "all-loop-historical-census":
            add("claim", key, "fixed_gauge",
                "All named unitary classes in this historical manuscript have "
                "gauge groups SU2, SU3 or SU4; other entries have non-unitary "
                "root systems. This is not a rank-substitution family.",
                colours=[2, 3, 4])
        else:
            group = json.dumps(row["group"])
            colours = sorted(set(map(int, re.findall(r"SU\((\d+)\)", group))))
            if "SU(" in group and not colours:
                raise ArithmeticError(f"Unclassified general unitary claim: {key}")
            if any(word in group for word in ("Any", "Every", "All", "all campaign")):
                raise ArithmeticError(f"Unclassified general claim: {key}")
            add("claim", key, "fixed_gauge",
                "Every primitive construction in this record has the explicitly "
                "listed gauge algebra; charge parameters do not change that "
                "algebra. Orthogonal, symplectic and exceptional root systems "
                "are not isomorphic to SU(N) for N>=5. Any same-gauge "
                "intersection remains unresolved and must fail closed.",
                colours=colours, original_gauge_domain=row["group"])

    seven = {"su3_level24_primitive_rectangle", "seven_letter_rectangle_colour_classification",
             "su3_seven_letter_exterior_translations"}
    nine = {"su4_registered_pure_dotted_primitive", "nine_letter_rectangle_all_colours",
            "nine_letter_four_colour_survival", "su4_rectangle_all_lengths"}
    for key, row in evidence.items():
        if key in seven or key in nine:
            is_seven = key in seven
            add("evidence", key, "fixed_diagram",
                "The public complete colour classification is for this fixed "
                "Taylor diagram and length. Its nonzero primitive has exactly "
                "the listed colour count; it has no closed nonexact lift to "
                "larger colours. Products and chain-map descendants of a "
                "closed exact specialization remain exact. The formula does "
                "not assert a rank-dependent change of diagram or length.",
                colours=[3 if is_seven else 4],
                diagram=[5, 5] if is_seven else [6, 6],
                length=7 if is_seven else 9,
                total_degree=10 if is_seven else 12,
                charge_conjugation=-1,
                applies_to="the primitive seed; positive proper products are covered separately",
                descendants_included=True,
                rank_specialization_zero_outside_colours=True,
                rank_zero_scope="the displayed fixed seed diagram and length",
                descendant_rule="A descendant of a closed exact specialization is exact. "
                "A formula at a different rank without a closed seed and a "
                "proved rank-substitution construction is not an already "
                "registered family member merely by resemblance.")
        elif key in EVIDENCE_METHODS:
            add("evidence", key, "non_family",
                "This entry records conventions, methods, calibration, review, "
                "a physical diagnostic, or background context. Its scientific "
                "class examples are supplied controls or separately registered "
                "families; no additional primitive constructor is asserted.")
        elif key in EVIDENCE_STABLE:
            add("evidence", key, "stable",
                "The source classes are scalar/graviton traces and their "
                "products. The SU6 fifth-power target is the fifth power of "
                "the quadratic pure-dotted trace. They specialize from stable "
                "rank and have no negative pure-dotted cohomology component.")
        elif key == "so6_wrapped_d3_pfaffian_pairings":
            add("evidence", key, "fixed_gauge",
                "This is the SO6=SU4 gauge-algebra isomorphism only; no "
                "SU(N>=5) primitive construction is asserted.", colours=[4])
        elif key.startswith("su3_su4_"):
            add("evidence", key, "fixed_gauge",
                "This entry explicitly covers the two registered SU3 and SU4 "
                "full-jet windows. It asserts no higher-rank primitive "
                "construction.", colours=[3, 4])
        elif key in EVIDENCE_SU3 or key.startswith("su3_"):
            add("evidence", key, "fixed_gauge",
                "This entry's native constructions and descendants have "
                "gauge algebra SU3. No rank-changing primitive formula is "
                "asserted. Same-gauge comparisons remain unresolved.", colours=[3])
        elif key.startswith("su4_"):
            add("evidence", key, "fixed_gauge",
                "This entry's native constructions and descendants have "
                "gauge algebra SU4. No rank-changing primitive formula is "
                "asserted. Same-gauge comparisons remain unresolved.", colours=[4])
        elif key in EVIDENCE_SU34 or key.startswith("unitary_"):
            add("evidence", key, "fixed_gauge",
                "All finite class constructions in this entry are in its "
                "registered SU3/SU4 windows. Any general character or Ward "
                "identity is a method, not an additional primitive family. "
                "Same-gauge comparisons remain unresolved.", colours=[3, 4])
        elif key.startswith(("f4_", "g2_", "sp3_", "sp4_", "so", "bmn_",
                             "level30_", "exceptional_", "complete_g2_")) or key in {
            "fortuity", "relation_certificate", "rank_window", "orthogonal_d3",
            "mixed_orthogonal", "orthogonal_first_family", "physical_usp4_block",
            "physical_first_quantum_channel", "orthogonal_first_rule_20261204",
            "orthogonal_unbounded_proof_20261204", "structural_uniform_20261204",
            "structural_uniform_review_20261204", "complete_bmn_level30_sp3_g2",
        }:
            add("evidence", key, "fixed_gauge",
                "The constructed classes have orthogonal, symplectic or "
                "exceptional gauge algebra. None is isomorphic to SU(N) for "
                "N>=5; this does not register a cross-root-system primitive "
                "family. The source's exact domain remains unchanged.", colours=[])
        else:
            raise ArithmeticError(f"Unclassified public evidence entry: {key}")
    covered = [identifier for rule in rules for identifier in rule["ids"]]
    expected = {"claim:" + row["id"] for row in claims} | {
        "evidence:" + key for key in evidence
    }
    if len(covered) != len(expected) or set(covered) != expected:
        raise ArithmeticError("A public family-producing source is unclassified or duplicated")
    return rules


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def git_file(repository, commit, path):
    return subprocess.check_output(
        ["git", "show", f"{commit}:{path}"], cwd=repository
    )


def check(raw, record):
    if len(raw) != record["bytes"] or digest(raw) != record["sha256"]:
        raise ArithmeticError(f"Public archived bytes differ: {record['path']}")


def calculate(repository):
    root = "research-roadmap/claim-ledger/"
    manifest_raw = git_file(repository, BASELINE, root + "ARTIFACTS.json")
    blob = hashlib.sha1(
        b"blob " + str(len(manifest_raw)).encode() + b"\0" + manifest_raw
    ).hexdigest()
    if blob != MANIFEST_BLOB:
        raise ArithmeticError("The frozen public manifest differs")
    manifest = json.loads(manifest_raw)
    chunks = []
    for record in manifest["chunks"]:
        raw = git_file(repository, BASELINE, root + record["path"])
        check(raw, record)
        chunks.append(raw)
    packed = b"".join(chunks)
    if len(packed) != manifest["xz_bytes"] or digest(packed) != manifest["xz_sha256"]:
        raise ArithmeticError("The complete public compressed archive differs")
    raw = lzma.decompress(packed)
    if len(raw) != manifest["raw_bytes"] or digest(raw) != manifest["raw_sha256"]:
        raise ArithmeticError("The complete public raw archive differs")
    data, hashes = {}, {}
    for record in manifest["files"]:
        if record["path"] not in READ_FILES:
            continue
        part = raw[record["offset"] : record["offset"] + record["bytes"]]
        check(part, record)
        data[record["path"]] = json.loads(part)
        hashes[record["path"]] = digest(part)
    claims = data["claims.json"]["claims"]
    claim_by_id = {row["id"]: row for row in claims}
    native = data["advertised-native-inputs.json"]
    inventory = data["inventory/manifest.json"]
    evidence_raw = git_file(repository, EVIDENCE, "research-roadmap/unified/evidence.json")
    evidence = json.loads(evidence_raw)
    pure = []
    for row in native["records"]:
        item = row["native_input"]
        if item["native_weight"][:3] != [0, 0, 0]:
            continue
        pure.append(
            dict(
                id=row["id"],
                native_weight=item["native_weight"],
                letter_length=item["letter_length"],
                claim_ids=row["claim_ids"],
                original_claim_groups={
                    key: claim_by_id[key]["group"] for key in row["claim_ids"]
                },
            )
        )
    unitary_claims = []
    for row in claims:
        group = json.dumps(row["group"])
        if "SU(" not in group:
            continue
        unitary_claims.append(
            {key: row[key] for key in (
                "id", "title", "group", "charges", "proposition", "scope", "proof_status"
            )}
        )
    relevant_evidence = {}
    for key, row in evidence.items():
        # Preserve complete metadata for every unitary-labelled public item.
        text = json.dumps(row).lower()
        if any(word in text for word in (
            "unitary", "su3", "su4", "su5", "su6", "su(", "rectangle", "pure-dotted"
        )):
            relevant_evidence[key] = row
    result = dict(
        scope="Public registry metadata only; no prospective target computation or candidate.",
        baseline_commit=BASELINE,
        baseline_manifest_git_blob=blob,
        baseline_manifest_sha256=digest(manifest_raw),
        verified_archive_sha256=manifest["raw_sha256"],
        verified_public_file_sha256=hashes,
        canonical_claim_count=len(claims),
        named_finite_native_input_count=len(native["records"]),
        quantified_domain_count=len(native["quantified_charge_domains"]),
        immutable_document_occurrence_count=inventory["document_count"],
        missing_public_reference_count=inventory["missing_reference_count"],
        public_unbounded_families=native["unbounded_families"],
        public_pure_dotted_primary_inputs=pure,
        pure_dotted_primary_count_by_letter_length=dict(sorted(Counter(
            row["letter_length"] for row in pure
        ).items())),
        all_unitary_claim_metadata=unitary_claims,
        all_claim_metadata=[{key: row[key] for key in (
            "id", "title", "group", "charges", "proposition", "scope", "proof_status"
        )} for row in claims],
        evidence_commit=EVIDENCE,
        evidence_sha256=digest(evidence_raw),
        evidence_entry_count=len(evidence),
        all_evidence_titles={key: row["title"] for key, row in evidence.items()},
        all_unitary_labelled_evidence_metadata=relevant_evidence,
        all_evidence_metadata=evidence,
        rules=semantic_rules(claims, evidence),
        complete_classification=True,
        classification_scope={
            "gauge_family": "SU(N)",
            "minimum_colours": 5,
            "smaller_colour_counts": "unresolved; fail closed",
            "same_gauge_fixed_family_intersection": "unresolved; fail closed",
            "unknown_rule_or_unresolved_intersection": "fail closed; zero novelty credit",
            "stable_rule_requires": "complete negative pure-dotted stable theorem",
            "descendants_and_products_require": "complete lower-factor and parent certificates",
        },
    )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, default=Path(__file__).resolve().parents[2])
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve())
    raw = (json.dumps(result, sort_keys=True, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The public registry receipt differs")
    print(json.dumps({key: result[key] for key in (
        "canonical_claim_count", "named_finite_native_input_count",
        "quantified_domain_count", "evidence_entry_count"
    )}, sort_keys=True))
