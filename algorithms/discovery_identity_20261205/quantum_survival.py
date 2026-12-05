#!/usr/bin/env python3
"""Compose complete classical certificates into a conditional quantum decision.

This is a certificate assembler, not a new quantum kernel calculation.
It preserves the public manuscript's pagewise Cartan-image, full native
kernel, equivariance, and bounded-filtration comparison hypotheses.
"""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import time

from quantum_inventory import quantum_channels


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MANUSCRIPT = "dce551d92bb68944579064e256fbc07a797deca6"
LABEL = "prop-cartan-image-vanishing"


class IncompleteCertificate(ValueError):
    pass


def require(condition, reason):
    if not condition:
        raise IncompleteCertificate(reason)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_pin(pin, pins, root=ROOT, parse=True):
    require(isinstance(pin, dict) and set(pin) >= {"path", "sha256"}, "Missing pinned evidence.")
    path = root / pin["path"]
    require(path.is_file(), "Missing evidence file: " + str(pin["path"]))
    actual = digest(path)
    require(actual == pin["sha256"], "Evidence hash mismatch: " + str(pin["path"]))
    pins[pin["path"]] = actual
    return json.loads(path.read_text()) if parse else path.read_bytes()


def authenticate_sources(receipt, pins, root):
    require(isinstance(receipt.get("source_files"), list) and receipt["source_files"],
            "A computed receipt must pin its source files.")
    for pin in receipt["source_files"]:
        load_pin(pin, pins, root, parse=False)


def same_domain(receipt, rank, target, length_key="length"):
    require(receipt.get("rank") == rank, "Certificate rank differs from requested rank.")
    require(tuple(receipt.get("weight", ())) == tuple(target["weight"]),
            "Certificate weight differs from complete required channel.")
    require(receipt.get(length_key) == target["length"],
            "Certificate length differs from complete required channel.")


def validate_zero_quotient(receipt, review, rank, target):
    same_domain(receipt, rank, target, "source_length")
    same_domain(review, rank, target, "source_length")
    require(target["length"] % 2 == 1, "Odd stable-cohomology theorem does not cover this channel.")
    require(receipt.get("schema") in {"native-identity-cartan-fortuity-v1",
                "native-filtered-identity-fortuity-v1"}, "Unsupported quotient certificate schema.")
    require(receipt.get("status") == "proved-zero" and receipt.get("fortuitous_dimension") == 0,
            "The complete relation quotient has not been proved zero.")
    require(review.get("passed") is True, "The independent quotient review did not pass.")
    require(review.get("complete_even_highest_weight_sector_all_fermion_degrees") is True,
            "The independent quotient review does not certify the complete highest-weight sector.")
    reviewed_dimension = review.get("fortuitous_relation_quotient_dimension",
                                   review.get("fortuitous_dimension"))
    require(reviewed_dimension == 0, "The independent review does not certify the zero quotient.")
    source_rank = receipt.get("exact_source_identity_image_rank",
                             receipt.get("source_identity_image_rank_lower_bound"))
    target_rank = receipt.get("exact_joint_target_rank",
                             receipt.get("joint_target_rank_lower_bound"))
    dimension = receipt.get("target_highest_identity_dimension")
    require(all(isinstance(x, int) and x >= 0 for x in (source_rank, target_rank, dimension)),
            "Missing nonnegative complete quotient ranks.")
    require(source_rank + target_rank == dimension, "The complete identity dimension is not saturated.")
    require(review.get("source_identity_image_rank") == source_rank and
            review.get("joint_target_rank") == target_rank and
            review.get("target_highest_identity_dimension") == dimension,
            "The independent quotient ranks disagree.")
    packet_hash = receipt.get("packet_sha256")
    reviewed_hashes = review.get("packet_sha256", {})
    if isinstance(reviewed_hashes, str):
        reviewed_hashes = {"packet": reviewed_hashes}
    require(isinstance(packet_hash, str) and packet_hash in reviewed_hashes.values(),
            "The independent review is not bound to this quotient packet.")
    return {"kind": "complete-identity-quotient", "weight": target["weight"],
            "length": target["length"], "stable_cohomology_dimension": 0,
            "fortuitous_quotient_dimension": 0, "finite_cohomology_dimension": 0,
            "source_identity_image_rank": source_rank, "joint_target_rank": target_rank,
            "target_identity_dimension": dimension, "packet_sha256": packet_hash}


def accepted_sp4_zero(evidence, role, rank, target, pins, root):
    # This strict adapter consumes an already accepted historical complete
    # proof. It neither fabricates a generic quotient receipt nor reruns the
    # separately authenticated 195-row native coefficient reconstruction.
    require(rank == 4 and role in ("incoming", "first_outgoing"),
            "The accepted Sp4 adapter cannot certify a different rank or channel.")
    receipt = load_pin(evidence.get("receipt"), pins, root)
    review = load_pin(evidence.get("independent_review"), pins, root)
    proof = evidence.get("proof")
    load_pin(proof, pins, root, parse=False)
    require(receipt.get("schema") == "sp4-complete-certificate-composition-116-plus-195-v1"
            and receipt.get("passed") is True, "Incomplete historical Sp4 closure record.")
    require(review.get("schema") == "sp4-final-independent-peer-replay-v1"
            and review.get("passed") is True and review.get("closure_scientific_fields_equal") is True,
            "Missing accepted final Sp4 peer replay.")
    require(review.get("closure_receipt_sha256") == evidence["receipt"]["sha256"] and
            review.get("proof_sha256") == proof["sha256"], "Sp4 final review binding differs.")
    require(receipt.get("input_sha256", {}).get(proof["path"]) == proof["sha256"],
            "The Sp4 closure does not authenticate its final proof.")
    incoming = receipt.get("complete_incoming_source", {})
    require(incoming.get("dimension") == 9389 and incoming.get("incoming_rank") == 3751
            and incoming.get("outgoing_rank") == 5638 and incoming.get("cohomology_dimension") == 0,
            "Historical complete incoming equality differs.")
    require(review.get("boundary_exact_rational_rank") == 116 and
            review.get("augmented_exact_rational_rank") == 195 and
            review.get("complete_identity_dimension") == 311 and
            review.get("finite_source_cohomology") == 0,
            "Historical complete identity equality differs.")
    require(receipt.get("first_outgoing_target_cohomology") == 0,
            "Historical first outgoing acyclicity is not certified.")
    expected = (0, 0, 8, 3, 3) if role == "incoming" else (2, 2, 6, 1, 1)
    require(tuple(target["weight"]) == expected and target["length"] == 11,
            "Historical Sp4 proof does not match the required full channel.")
    return {"kind": "accepted-Sp4-final-composition", "weight": target["weight"],
            "length": target["length"], "finite_cohomology_dimension": 0,
            "historical_native_replay_rerun": False,
            "accepted_final_receipt_sha256": evidence["receipt"]["sha256"],
            "accepted_final_peer_sha256": evidence["independent_review"]["sha256"]}


def validate_second_target(dimension, certificate, review, certificate_hash, rank, target):
    for receipt in (dimension, certificate, review):
        same_domain(receipt, rank, target)
        require(receipt.get("passed", True) is True, "A second-target receipt reports failure.")
    require(certificate.get("schema") == "complete-stable-cycles-finite-Cartan-v1",
            "Unsupported finite Cartan certificate schema.")
    rows = dimension.get("complete_characters", [])
    require(len(rows) == 2 and [x.get("length") for x in rows] ==
            [target["length"], target["length"] + 1], "Missing complete adjacent characters.")
    for row in rows:
        require(row["stable_dimension"] - row["finite_dimension"] == row["identity_dimension"] >= 0,
                "Complete character subtraction disagrees.")
        require(sum(row["stable_fermion_pieces"].values()) == row["stable_dimension"] and
                sum(row["finite_fermion_pieces"].values()) == row["finite_dimension"],
                "The complete all-fermion-degree character totals disagree.")
    require(target["length"] == 2 * rank + 2 and sum(target["weight"]) == target["length"] + 1,
            "The first-identity/all-linear second-target formula does not apply.")
    conditions = dimension.get("proof_conditions", {})
    for field in ("first_identity_length", "terminal_letters_all_linear", "terminal_length_odd",
                  "terminal_Q0_exactly_zero", "terminal_universal_Cartan_exactly_zero"):
        require(conditions.get(field) is True, "A second-target proof hypothesis is absent: " + field)
    require(conditions.get("universal_Cartan_top_coefficient") == 2 ** (rank + 1),
            "The literal native leading Cartan coefficient differs.")
    finite = dimension.get("finite_cohomology_dimension")
    stable = dimension.get("stable_cohomology_dimension")
    require(isinstance(finite, int) and finite >= 0 and isinstance(stable, int) and
            finite == stable + rows[1]["identity_dimension"] - rows[0]["identity_dimension"],
            "The exact complete second-target cohomology formula disagrees.")
    require(dimension.get("joint_rank_on_first_identity_space") == rows[0]["identity_dimension"] and
            dimension.get("joint_rank_on_terminal_identity_space") == 0,
            "The first-identity and terminal joint ranks disagree.")
    require(certificate.get("stable_highest_dimension") == stable,
            "Stable character and constructed classes disagree.")
    minor = certificate.get("finite_minor", {})
    require(certificate.get("finite_Cartan_rank") == finite and minor.get("order") == finite,
            "The actual finite Cartan lower bound does not saturate the complete cohomology dimension.")
    require(review.get("passed") is True and review.get("certificate_sha256") == certificate_hash,
            "Missing independent literal finite Cartan review of this certificate.")
    require(review.get("minor_order") == finite and review.get("highest_native_cycles_checked") == finite
            and review.get("direct_colour_minor_entries") == finite * finite,
            "The literal finite Cartan review did not check the complete decisive minor.")
    det = int(minor.get("determinant_integer", 0))
    prime = certificate.get("prime")
    require(isinstance(prime, int) and prime > 2 and det != 0 and det % prime != 0,
            "The actual finite Cartan minor has no nonzero exact determinant.")
    require(int(review.get("determinant_integer", 0)) == det and
            review.get("determinant_mod_prime") == minor.get("determinant_mod_prime") == det % prime,
            "The independent literal finite Cartan determinant disagrees.")
    return {"weight": target["weight"], "length": target["length"],
            "stable_cohomology_dimension": stable, "finite_cohomology_dimension": finite,
            "actual_finite_Cartan_rank": finite, "Cartan_kernel_on_cohomology": 0,
            "minor_determinant_integer": str(det), "minor_determinant_mod_prime": det % prime,
            "prime": prime, "formula": "finite_H = stable_H + terminal_I - first_I"}


def assemble(manifest, root=ROOT):
    require(manifest.get("schema") == "two-order-symplectic-quantum-survival-input-v1",
            "Unsupported quantum survival input schema.")
    rank = manifest.get("rank")
    require(isinstance(rank, int) and rank >= 3, "The declared generic symplectic family requires rank>=3.")
    hypotheses = manifest.get("adopted_hypotheses", {})
    require(hypotheses.get("manuscript_commit") == MANUSCRIPT and
            hypotheses.get("pagewise_Cartan_image_label") == LABEL,
            "The adopted manuscript theorem is not pinned to the audited version.")
    for field in ("full_native_kernel_and_formal_comparison", "same_native_differential_and_normalization",
                  "equivariance_under_even_highest_weight_projection", "bounded_native_Taylor_filtration"):
        require(hypotheses.get(field) is True, "Missing adopted quantum hypothesis: " + field)
    pins = {}
    proofs = manifest.get("proofs", {})
    for name in ("stable_reversal_and_Cartan", "first_identity_module", "quantum_scope", "manuscript_audit"):
        load_pin(proofs.get(name), pins, root, parse=False)
    channels = quantum_channels(rank)
    zero = {}
    for role, target in (("incoming", channels["incoming_sources"][0]),
                         ("first_outgoing", channels["outgoing_residuals"][0])):
        evidence = manifest.get("zero_channels", {}).get(role, {})
        if evidence.get("kind") == "accepted-Sp4-final-composition":
            zero[role] = accepted_sp4_zero(evidence, role, rank, target, pins, root)
        else:
            require(evidence.get("kind") == "complete-identity-quotient", "Missing complete zero-channel evidence.")
            receipt = load_pin(evidence.get("receipt"), pins, root)
            review = load_pin(evidence.get("independent_review"), pins, root)
            packet = evidence.get("packet")
            load_pin(packet, pins, root, parse=False)
            require(receipt.get("packet_sha256") == packet["sha256"], "Quotient packet hash mismatch.")
            zero[role] = validate_zero_quotient(receipt, review, rank, target)
    second = manifest.get("second_target", {})
    dimension = load_pin(second.get("dimension"), pins, root)
    certificate = load_pin(second.get("finite_Cartan"), pins, root)
    review = load_pin(second.get("independent_review"), pins, root)
    for receipt in (dimension, certificate, review):
        authenticate_sources(receipt, pins, root)
    last = validate_second_target(dimension, certificate, review, second["finite_Cartan"]["sha256"],
                                  rank, channels["outgoing_residuals"][1])
    return {"schema": "complete-two-order-symplectic-quantum-survival-v1", "passed": True,
            "rank": rank, "parent": channels["parent"], "complete_quantum_channels": channels,
            "zero_channels": zero, "second_target": last, "input_sha256": pins,
            "adopted_hypotheses": hypotheses,
            "conclusions": {"first_outgoing_induced_map": "zero on the complete parent sector",
                "second_outgoing_induced_map": "zero, with every homogeneous first correction retained",
                "incoming_positive_order_one_source_cohomology": 0,
                "higher_outgoing_orders_absent_from": 3, "higher_incoming_orders_absent_from": 2,
                "complete_correction_equations": ["Q0 O1 = -Q1 O0", "Q0 O2 = -Q1 O1 - Q2 O0"],
                "formal_closure": "Q(O0 + hbar O1 + hbar^2 O2) = 0",
                "all_nonzero_classical_parent_classes_have_formal_completion": True,
                "all_nonzero_classical_parent_classes_survive_Laurent_localization": True},
            "scope": "Conditional formal perturbative survival of every nonzero classical class in the declared parent highest-weight sector under the explicitly retained adopted hypotheses.",
            "classical_parent_nonzero_existence_proved_by_this_assembler": False,
            "explicit_O1_O2_arrays_supplied": False, "physical_claim": False,
            "nonperturbative_claim": False, "quantum_product_independence_claim": False,
            "new_score_points": 0,
            "source_sha256": {str(path.relative_to(root)): digest(path) for path in
                              (Path(__file__).resolve(), HERE / "quantum_inventory.py")}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    wall, cpu = time.monotonic_ns(), time.process_time_ns()
    result = assemble(json.loads(args.manifest.read_text()))
    result["manifest_sha256"] = digest(args.manifest)
    result["resources"] = {"wall_ns": time.monotonic_ns() - wall,
                           "CPU_ns": time.process_time_ns() - cpu,
                           "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024}
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": result["passed"], "rank": result["rank"],
                      "second_target": result["second_target"], "resources": result["resources"]}))


if __name__ == "__main__":
    main()
