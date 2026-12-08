#!/usr/bin/env python3
"""Derive the exact long sequence from independently reviewed overlapping tasks."""
import argparse
import json
from pathlib import Path

import independent_review as check


def review(packet_root, output):
    packets = {y: Path(packet_root)/f"sp3-y{y}" for y in (8, 9, 10)}
    certificates = {y: check.load(path/"finite_certificate.json") for y, path in packets.items()}
    reviews = {y: check.load(path/"verification.json") for y, path in packets.items()}
    formal = {y: check.load(path/"formal_complex.json.gz") for y, path in packets.items()}
    pins = {}
    for y, path in packets.items():
        assert reviews[y]["passed"]
        for name in ("finite_certificate.json", "formal_complex.json.gz", "receipt.json"):
            assert check.sha(path/name) == reviews[y]["packet_sha256"][name]
        pins[str(y)] = {name: check.sha(path/name) for name in
                       ("finite_certificate.json", "formal_complex.json.gz", "verification.json")}
        assert certificates[y]["weight"] == [3, 3, 5, 0, 0] and certificates[y]["rank"] == 3
    for y in (8, 9):
        assert formal[y]["bases"][str(y+1)] == formal[y+1]["bases"][str(y+1)]
        assert certificates[y]["formal_outgoing_dimension"] == certificates[y+1]["formal_source_dimension"]
        assert certificates[y]["finite_outgoing_dimension"] == certificates[y+1]["finite_source_dimension"]
    last = check.literal.decode_rows(formal[10]["bases"]["11"])
    assert len(last) == 228 and all(not check.literal.q_literal(row) for row in last)
    assert check.character_dimension(3, (3, 3, 5, 0, 0), 12) == {}
    assert check.character_dimension(12, (3, 3, 5, 0, 0), 12) == {}
    stable9 = (certificates[9]["formal_source_dimension"]
               - certificates[8]["stable_image_rank_over_Q"]
               - certificates[9]["stable_image_rank_over_Q"])
    finite9 = (certificates[9]["finite_source_dimension"]
               - certificates[8]["finite_image_rank_over_Q"]
               - certificates[9]["finite_image_rank_over_Q"])
    identity10 = (certificates[10]["complete_identity_dimension"]
                  - certificates[9]["identity_image_rank_over_Q"]
                  - certificates[10]["identity_image_rank_over_Q"])
    stable10 = (certificates[10]["formal_source_dimension"]
                - certificates[9]["stable_image_rank_over_Q"]
                - certificates[10]["stable_image_rank_over_Q"])
    finite10 = (certificates[10]["finite_source_dimension"]
                - certificates[9]["finite_image_rank_over_Q"]
                - certificates[10]["finite_image_rank_over_Q"])
    identity11 = (certificates[10]["formal_outgoing_dimension"]
                  - certificates[10]["finite_outgoing_dimension"]
                  - certificates[10]["identity_image_rank_over_Q"])
    assert (stable9, finite9, identity10, stable10, finite10, identity11) == (0, 1, 16, 29, 14, 0)
    rank_connecting = finite9
    rank_identity_to_stable = identity10 - rank_connecting
    rank_stable_to_finite = stable10 - rank_identity_to_stable
    assert rank_stable_to_finite == finite10 == 14
    result = {
        "passed": True, "schema": "independent-overlapping-quotient-panel-LES-v1",
        "rank": 3, "weight": [3, 3, 5, 0, 0], "packet_sha256": pins,
        "overlapping_full_basis_equality": {"length9": True, "length10": True},
        "literal_Q0_zero_length11_full_basis_rows": len(last),
        "complete_length12_character_dimensions": {"finite": {}, "stable": {}},
        "charge_length_bound": {"sum_native_charges": 11,
            "minimum_nonzero_letter_charge": 1, "length12_impossible": True},
        "exact_cohomology_dimensions": {
            "stable9": {"dimension": stable9, "calculation": "2870 - 1672 - 1198 = 0"},
            "finite9": {"dimension": finite9, "calculation": "2689 - 1607 - 1081 = 1"},
            "identity10": {"dimension": identity10, "calculation": "174 - 116 - 42 = 16"},
            "stable10": {"dimension": stable10, "calculation": "1455 - 1198 - 228 = 29"},
            "finite10": {"dimension": finite10, "calculation": "1281 - 1081 - 186 = 14"},
            "identity11": {"dimension": identity11, "calculation": "(228 - 186) - 42 - 0 = 0"}},
        "exact_sequence_dimensions": [0, 1, 16, 29, 14, 0],
        "successive_map_ranks": [0, 1, 15, 14, 0],
        "connecting_image_dimension": 1,
        "stable_specialization_kernel_dimension": 15,
        "fortuitous_quotient_dimension_at9": 1,
        "fortuitous_quotient_dimension_at10": 0,
        "stable_acyclicity_assumed": False,
        "primitive_quotient_claim": None, "quantum_lift_claim": None, "score_claim": None,
        "reviewer_source_sha256": {
            Path(__file__).name: check.sha(Path(__file__)),
            "independent_review.py": check.sha(Path(check.__file__))}}
    Path(output).write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = review(args.packet_root, args.output)
    print(json.dumps({key: value for key, value in result.items()
                      if key != "packet_sha256"}, sort_keys=True))
