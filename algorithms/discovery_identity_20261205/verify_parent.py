#!/usr/bin/env python3
"""Independently replay a generic transported native parent certificate.

Odd actions use casimir_omega.unit, whose letter formula is separate
from super_transport.apply. The compact highest projector is shared;
all resulting literal raising equations and exact scales are checked.
Only the identity is transported forward: the complete parent Q0 is
independently evaluated, so the large parent forward construction is
not repeated.
"""
from collections import Counter
from fractions import Fraction
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import resource
import sys
import time

import highest_preimage
import universal_cartan
from trial_limits import apply_limits


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
sys.path.insert(0, str(ROOT / "algorithms/sp4_discovery_20261204"))
import sp3_native as native
from sp3_verify import canonical_literal, q_literal, raising_literal
import casimir_omega


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    path = Path(path)
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_text())


def decode(rows):
    answer = {}
    for value, traces in rows:
        word = tuple(tuple((int(a), int(b), tuple(theta)) for a, b, theta in trace) for trace in traces)
        coefficient = Fraction(value)
        sign, canonical = canonical_literal(word)
        if not coefficient or sign != 1 or canonical != word or word in answer:
            raise ValueError("A saved native row contains zero, duplicate or noncanonical coordinates.")
        answer[word] = coefficient
    return answer


def domain(row, weight, length):
    for word in row:
        letters = [letter for trace in word for letter in trace]
        actual = (sum(x[0] for x in letters), sum(x[1] for x in letters)) + tuple(
            sum(i in x[2] for x in letters) for i in range(3))
        if actual != tuple(weight) or len(letters) != length:
            raise ValueError("A native coordinate lies outside the complete declared sector.")


def all_highest(row):
    return all(not raising_literal(row, axis) for axis in (1, 2, 3))


def run(rank, parent_receipt, parent_packet, companion_packet, companion_review,
        *, cpu_seconds=600, address_space_bytes=4294967296):
    limits = apply_limits(cpu_seconds, address_space_bytes)
    wall, cpu = time.monotonic_ns(), time.process_time_ns()
    if not isinstance(rank, int) or rank < 3:
        raise ValueError("The declared generic domain requires rank>=3.")
    paths = list(map(Path, (parent_receipt, parent_packet, companion_packet, companion_review)))
    receipt, saved, quotient, peer = map(read, paths)
    parent_weight = (1, 1, 2 * rank - 1, 2, 2)
    companion_weight, length = (3, 3, 2 * rank - 1, 0, 0), 2 * rank + 3
    if receipt.get("schema") != "generic-symplectic-parent-transport-v1" or receipt.get("passed") is not True:
        raise ValueError("Missing a complete parent construction receipt.")
    if (receipt.get("rank"), tuple(receipt.get("parent_weight", [])),
        tuple(receipt.get("companion_weight", [])), receipt.get("length")) != (
            rank, parent_weight, companion_weight, length):
        raise ValueError("Parent receipt rank/charges/length differ.")
    if receipt.get("packet_sha256") != digest(parent_packet):
        raise ValueError("The parent packet hash differs from its receipt.")
    historical_sources = receipt.get("source_sha256", {})
    if not historical_sources:
        raise ValueError("The parent receipt must retain its historical producer source hashes.")
    historical_current_match = {path: (ROOT / path).is_file() and digest(ROOT / path) == checksum
                                for path, checksum in historical_sources.items()}
    qreceipt = quotient["receipt"]
    for row, length_key in ((qreceipt, "source_length"), (peer, "source_length")):
        if (row.get("rank"), tuple(row.get("weight", [])), row.get(length_key)) != (rank, companion_weight, length):
            raise ValueError("Companion certificate/review domain differs.")
    if qreceipt.get("status") != "proved-relation-quotient" or qreceipt.get("fortuitous_dimension") != 1:
        raise ValueError("The complete companion quotient is not one-dimensional.")
    if peer.get("passed") is not True or peer.get("fortuitous_relation_quotient_dimension") != 1:
        raise ValueError("An independent complete one-dimensional companion review is required.")
    if digest(companion_packet) not in peer.get("packet_sha256", {}).values():
        raise ValueError("The companion independent review is bound to a different packet.")
    if peer["source_identity_image_rank"] + peer["joint_target_rank"] + 1 != peer["target_highest_identity_dimension"]:
        raise ValueError("The companion review does not saturate the complete dimension.")
    if len(quotient["fortuitous_relation_representatives"]) != 1 or len(quotient["identity_boundary_separating_functionals"]) != 1:
        raise ValueError("A unique certified companion relation and complete dual are required.")
    relation = decode(quotient["fortuitous_relation_representatives"][0])
    detector = decode(quotient["identity_boundary_separating_functionals"][0])
    parent, identity, returned_saved = (decode(saved[key]) for key in ("parent", "parent_identity", "returned_identity"))
    if decode(saved["companion_dual"]) != detector:
        raise ValueError("The saved parent dual differs from the complete companion quotient dual.")
    for row, weight, size in ((parent, parent_weight, length), (identity, parent_weight, length + 1),
        (relation, companion_weight, length + 1), (detector, companion_weight, length + 1),
        (returned_saved, companion_weight, length + 1)):
        domain(row, weight, size)
    if not parent or len(parent) != receipt["parent_terms"] or len(identity) != receipt["parent_identity_terms"]:
        raise ValueError("The saved complete parent term counts disagree.")

    def pairing(row):
        return sum((coefficient * detector.get(word, 0) for word, coefficient in row.items()), Fraction(0))

    if pairing(relation) != 1 or q_literal(relation) or universal_cartan.cartan(relation) or not all_highest(relation):
        raise ValueError("The complete companion relation or its exact normalization fails.")
    if q_literal(parent) != identity or not all_highest(parent) or not all_highest(identity):
        raise ValueError("The complete literal parent differential/raising equations fail.")
    print(json.dumps({"stage": "literal_parent_equations", "parent_terms": len(parent),
                      "identity_terms": len(identity), "passed": True}), flush=True)
    order = ((1, 0), (1, 1), (2, 0), (2, 1))
    if tuple(map(tuple, receipt.get("forward_order", []))) != order:
        raise ValueError("The recorded forward order differs from the registered native order.")
    reconstructed, stages = relation, []
    for flavour, dotted in order:
        reconstructed = casimir_omega.unit(reconstructed, flavour + 2, dotted)
        stages.append({"direction": "forward_identity", "flavour": flavour, "dotted": dotted,
                       "terms": len(reconstructed)})
    reconstructed = highest_preimage.highest(reconstructed, parent_weight, native)
    if reconstructed != identity or not all_highest(reconstructed):
        raise ValueError("Independent matrix-unit transport does not reproduce the exact finite identity.")
    returned = identity
    for flavour, dotted in reversed(order):
        # Native reverse B is minus the independently defined standard E_z,theta.
        returned = {word: -coefficient for word, coefficient in
                    casimir_omega.unit(returned, dotted, flavour + 2).items()}
        stages.append({"direction": "reverse_identity", "flavour": flavour, "dotted": dotted,
                       "terms": len(returned)})
    returned = highest_preimage.highest(returned, companion_weight, native)
    reverse_pairing = pairing(returned)
    if returned != returned_saved or not all_highest(returned) or not reverse_pairing:
        raise ValueError("Independent exact reverse return disagrees or has zero class pairing.")
    if reverse_pairing != Fraction(receipt["reverse_class_pairing"]):
        raise ValueError("The recorded reverse scale differs from its independently calculated value.")
    print(json.dumps({"stage": "independent_matrix_unit_return", "reverse_pairing": str(reverse_pairing),
                      "returned_terms": len(returned), "passed": True}), flush=True)
    casimir = Counter()
    for i in range(5):
        for j in range(5):
            term = casimir_omega.unit(casimir_omega.unit(relation, j, i), i, j)
            for word, coefficient in term.items():
                casimir[word] += (-1) ** int(j >= 2) * coefficient
    casimir = {word: coefficient for word, coefficient in casimir.items() if coefficient}
    eigenvalue = pairing(casimir)
    diagrams = [(3, 3) + (1,) * (2 * rank - 1), (4, 3) + (1,) * (2 * rank - 2),
                (4, 4) + (1,) * (2 * rank - 3)]
    eigenvalues = [-sum(diagram) + 2 * sum(column - row for row, width in enumerate(diagram)
                    for column in range(width)) for diagram in diagrams]
    if len(set(eigenvalues)) != 3 or eigenvalue not in eigenvalues:
        raise ValueError("The measured class Casimir does not select a complete possible module.")
    selected = diagrams[eigenvalues.index(eigenvalue)]
    if selected != diagrams[-1] or list(selected) != receipt["selected_coordinate_diagram"]:
        raise ValueError("The actual companion module is not the parent module certified by this route.")
    if eigenvalue != Fraction(receipt["measured_class_Casimir"]) or eigenvalues != receipt["complete_possible_Casimirs"]:
        raise ValueError("The independently measured full Casimir disagrees with its recorded value.")
    if q_literal(casimir) or universal_cartan.cartan(casimir) or not all_highest(casimir):
        raise ValueError("The complete Casimir image fails the exact connecting-quotient equations.")
    source_paths = {Path(__file__).resolve(), Path(casimir_omega.__file__).resolve(),
                    Path(highest_preimage.__file__).resolve(), Path(universal_cartan.__file__).resolve(),
                    HERE / "trial_limits.py", ROOT / "algorithms/native_solver_20261204/sp3_verify.py"}
    for module in tuple(sys.modules.values()):
        filename = getattr(module, "__file__", None)
        if filename:
            path = Path(filename).resolve()
            if path.is_relative_to(ROOT) and path.suffix == ".py":
                source_paths.add(path)
    return {"schema": "independent-generic-native-parent-v1", "passed": True, "rank": rank,
        "parent_weight": parent_weight, "companion_weight": companion_weight, "length": length,
        "parent_receipt_sha256": digest(parent_receipt), "parent_packet_sha256": digest(parent_packet),
        "companion_packet_sha256": digest(companion_packet), "companion_independent_review_sha256": digest(companion_review),
        "complete_companion_quotient_dimension": 1,
        "complete_even_highest_weight_sector_all_fermion_degrees": peer.get("complete_even_highest_weight_sector_all_fermion_degrees", False),
        "full_literal_parent_Q0_equals_saved_finite_identity": True,
        "all_parent_and_identity_raising_equations_zero": True,
        "full_independent_forward_identity_transport_equal": True,
        "full_independent_reverse_identity_equal": True,
        "reverse_class_pairing": str(reverse_pairing), "measured_class_Casimir": str(eigenvalue),
        "selected_coordinate_diagram": selected, "complete_possible_Casimirs": eigenvalues,
        "full_25_matrix_unit_Casimir_terms_replayed": True,
        "parent_terms": len(parent), "parent_identity_terms": len(identity),
        "returned_identity_terms": len(returned), "independent_transport_stages": stages,
        "independent_odd_implementation": "casimir_omega.unit; forward E_theta,z and reverse -E_z,theta",
        "shared_definition_limits": "The unchanged compact highest projector is shared; complete literal raising equations, the transported identity, every returned coefficient, and the exact quotient pairing are checked independently.",
        "input_sha256": {str(path.resolve().relative_to(ROOT)): digest(path) for path in paths},
        "historical_producer_source_sha256": historical_sources,
        "historical_producer_source_current_match": historical_current_match,
        "producer_provenance_scope": "The exact historical receipt and packet are authenticated. The producer is not executed; its original hashes remain recorded even if later validation-only edits changed the current producer. This verifier pins every source it actually executes.",
        "source_sha256": {str(path.relative_to(ROOT)): digest(path) for path in sorted(source_paths)},
        "resource_envelope": limits,
        "resources": {"CPU_ns": time.process_time_ns() - cpu, "wall_ns": time.monotonic_ns() - wall,
                      "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024},
        "scope": "Independent nonzero finite native parent binding and complete transport replay. Translation predecessor, primitive independence, novelty and quantum survival remain separate obligations.",
        "primitive_claim": False, "novelty_claim": False, "quantum_claim": False, "score_claim": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rank", type=int, required=True)
    parser.add_argument("--parent-receipt", type=Path, required=True)
    parser.add_argument("--parent-packet", type=Path, required=True)
    parser.add_argument("--companion-packet", type=Path, required=True)
    parser.add_argument("--companion-review", type=Path, required=True)
    parser.add_argument("--cpu-seconds", type=int, default=600)
    parser.add_argument("--memory-bytes", type=int, default=4294967296)
    parser.add_argument("--registration", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise FileExistsError("Preserve the existing independent parent review: " + str(args.out))
    if args.registration:
        registration = read(args.registration)
        if registration["rank"] != args.rank:
            raise ValueError("Control registration rank differs.")
        for path, checksum in registration["source_sha256"].items():
            if digest(ROOT / path) != checksum:
                raise ValueError("A prospectively registered verifier source changed.")
        for path, checksum in registration["input_sha256"].items():
            if digest(ROOT / path) != checksum:
                raise ValueError("A prospectively registered control input changed.")
    result = run(args.rank, args.parent_receipt, args.parent_packet, args.companion_packet,
                 args.companion_review, cpu_seconds=args.cpu_seconds, address_space_bytes=args.memory_bytes)
    if args.registration:
        result["registration_sha256"] = digest(args.registration)
        if result["reverse_class_pairing"] != registration["expected_known_reverse_pairing"]:
            raise ValueError("The registered existing-control reverse pairing differs.")
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "rank": args.rank, "reverse_class_pairing": result["reverse_class_pairing"],
                      "measured_class_Casimir": result["measured_class_Casimir"], "resources": result["resources"]}))
