#!/usr/bin/env python3
"""Check the complete overlapping mixed-flavour cohomology sequence."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import resource
import time

import independent_review as check


def review(packet_root, output):
    start, cpu = time.monotonic_ns(), time.process_time_ns()
    packet_root = Path(packet_root)
    packets = {length: packet_root / f"sp3-w3-2-3-1-0-y{length}" for length in (7, 8)}
    certificates, reviews, formal, pins = {}, {}, {}, {}
    for length, path in packets.items():
        certificate = check.old.load(path / "finite_certificate.json")
        reviewed = check.old.load(path / "independent_review.json")
        execution = check.old.load(path / "independent_review_execution.json")
        assert certificate["passed"] and reviewed["passed"] and execution["passed"]
        assert execution["exit_code"] == 0 and not execution["timed_out"]
        assert execution["source_pins_unchanged"]
        assert execution["review_sha256"] == check.old.sha(path / "independent_review.json")
        assert execution["log_sha256"] == check.old.sha(path / "independent_review.log")
        for name, digest in reviewed["packet_sha256"].items():
            assert Path(name).name == name and check.old.sha(path / name) == digest
        for record in (certificate, reviewed):
            assert (record["rank"], record["weight"], record["source_length"]) == (3, [3, 2, 3, 1, 0], length)
            assert record["fortuitous_quotient_dimension"] == 0
        assert certificate["all_fermion_degrees_retained"]
        assert certificate["differential_eliminated_jointly"]
        assert not certificate["stable_acyclicity_assumed"]
        certificates[length], reviews[length] = certificate, reviewed
        formal[length] = check.old.load(path / "formal_complex.json.gz")
        pins[str(length)] = {name: check.old.sha(path / name) for name in
            ("finite_certificate.json", "formal_complex.json.gz", "receipt.json",
             "independent_review.json", "independent_review_execution.json")}

    assert formal[7]["bases"]["8"] == formal[8]["bases"]["8"]
    assert formal[7]["basis_degrees"]["8"] == formal[8]["basis_degrees"]["8"]
    assert certificates[7]["formal_outgoing_dimension"] == certificates[8]["formal_source_dimension"]
    assert certificates[7]["finite_outgoing_dimension"] == certificates[8]["finite_source_dimension"]
    terminal = check.literal.decode_rows(formal[8]["bases"]["9"])
    assert len(terminal) == certificates[8]["formal_outgoing_dimension"] == 272
    assert all(not check.literal.q_literal(row) for row in terminal)
    assert all(a + b + len(theta) >= 1 for row in terminal for word in row
               for trace in word for a, b, theta in trace)
    weight = (3, 2, 3, 1, 0)
    assert sum(weight) == 9
    assert check.old.character_dimension(3, weight, 10) == {}
    assert check.old.character_dimension(10, weight, 10) == {}

    # The independent reviews promote the saturated modular ranks to exact
    # rational ranks. Never use an unsaturated lower bound as an equality.
    assert reviews[7]["stable_image_rank_over_Q"] == 865
    assert reviews[7]["finite_image_rank_over_Q"] == 865
    assert reviews[7]["identity_image_rank_over_Q"] == 0
    assert certificates[7]["complete_identity_dimension"] == 0
    assert reviews[8]["stable_image_rank_over_Q"] == 272
    assert reviews[8]["finite_image_rank_over_Q"] == 257
    assert reviews[8]["identity_image_rank_over_Q"] == 15
    assert certificates[8]["complete_identity_dimension"] == 20

    stable = (certificates[8]["formal_source_dimension"]
              - reviews[7]["stable_image_rank_over_Q"]
              - reviews[8]["stable_image_rank_over_Q"])
    finite = (certificates[8]["finite_source_dimension"]
              - reviews[7]["finite_image_rank_over_Q"]
              - reviews[8]["finite_image_rank_over_Q"])
    identity = (certificates[8]["complete_identity_dimension"]
                - reviews[7]["identity_image_rank_over_Q"]
                - reviews[8]["identity_image_rank_over_Q"])
    outgoing_identity_dimension = (certificates[8]["formal_outgoing_dimension"]
                                   - certificates[8]["finite_outgoing_dimension"])
    outgoing_identity_cohomology = outgoing_identity_dimension - reviews[8]["identity_image_rank_over_Q"]
    assert (stable, finite, identity, outgoing_identity_cohomology) == (33, 28, 5, 0)
    # The preceding fortuitous quotient is the image of the connecting map.
    connecting_rank = reviews[7]["fortuitous_quotient_dimension"]
    inclusion_rank = identity - connecting_rank
    specialization_rank = stable - inclusion_rank
    assert (connecting_rank, inclusion_rank, specialization_rank) == (0, 5, 28)
    assert specialization_rank == finite

    paths = (Path(__file__), Path(check.__file__), check.OLD_REVIEW,
             Path(check.literal.__file__), check.old.CHARACTER_CHECK)
    result = {"passed": True, "schema": "independent-complete-mixed-overlap-LES-v1",
        "group": "Sp", "rank": 3, "weight": list(weight), "packet_sha256": pins,
        "both_complete_independent_reviews_passed": True,
        "overlapping_length8_full_basis_literal_equality": True,
        "overlapping_length8_degree_order_literal_equality": True,
        "literal_Q0_zero_terminal_length9_rows": len(terminal),
        "complete_length10_character_dimensions": {"finite": {}, "stable": {}},
        "charge_length_bound": {"sum_native_charges": 9,
            "minimum_nonconstant_letter_charge": 1, "length10_impossible": True},
        "exact_cohomology_dimensions": {
            "stable8": {"dimension": stable, "calculation": "1170 - 865 - 272 = 33"},
            "finite8": {"dimension": finite, "calculation": "1150 - 865 - 257 = 28"},
            "identity8": {"dimension": identity, "calculation": "20 - 0 - 15 = 5"},
            "identity9": {"dimension": outgoing_identity_cohomology,
                          "calculation": "(272 - 257) - 15 - 0 = 0"}},
        "exact_sequence_dimensions": [0, 5, 33, 28, 0],
        "successive_map_ranks": [0, 5, 28, 0],
        "preceding_connecting_image_dimension": connecting_rank,
        "stable_specialization_kernel_dimension": inclusion_rank,
        "stable_specialization_image_dimension": specialization_rank,
        "stable_specialization_surjective": True,
        "finite_classes_with_stable_closed_lifts": finite,
        "fortuitous_quotient_dimension_at8": 0,
        "stable_acyclicity_assumed": False,
        "primitive_quotient_claim": None, "quantum_lift_claim": None, "score_claim": None,
        "reviewer_source_sha256": {str(path.relative_to(check.ROOT)): check.old.sha(path) for path in paths},
        "independence": "Authenticates both complete independent packet reviews; compares literal overlapping bases; checks every terminal derivative with the separate literal Q0 implementation, not the producer's native.q.",
        "wall_ns": time.monotonic_ns() - start, "parent_cpu_ns": time.process_time_ns() - cpu,
        "peak_parent_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    Path(output).write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = review(args.packet_root, args.output)
    print(json.dumps({"passed": result["passed"],
        "exact_sequence_dimensions": result["exact_sequence_dimensions"],
        "terminal_derivatives_checked": result["literal_Q0_zero_terminal_length9_rows"],
        "wall_ns": result["wall_ns"]}, sort_keys=True))
