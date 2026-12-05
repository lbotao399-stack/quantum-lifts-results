#!/usr/bin/env python3
"""Independent terminal Pfaffian replay and direct 2607-square determinant.

The production Schur complement is not imported or trusted. All five complete
terminal identities are regenerated from independent matching/crossing signs,
the upstream native canonicalizer and the rational compact projector. The
complete raw-word minor is then rebuilt directly from the upstream native Q0.
The final dimension argument uses authenticated independent formal ranks and
the independently checked 58 actual identity images.
"""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import pickle
import resource
import time

from flint import nmod_mat
import verify_first_identity_images as replay


def contraction_inventory(pattern):
    # Every vertex has two half-edges; the ten marked endpoints are the even
    # half-edges of vertices 0,...,9. These are the three complementary graphs.
    fixed_by_pattern = {
        0: ((1, 20), (21, 22), (3, 23), (5, 7), (9, 11), (13, 15), (17, 19)),
        1: ((1, 20), (3, 21), (5, 22), (7, 23), (9, 11), (13, 15), (17, 19)),
        2: ((1, 3), (5, 7), (9, 11), (13, 15), (17, 19), (21, 22), (20, 23)),
    }
    result = []
    for pairs in replay.matchings(set(range(10))):
        crossings = sum(a < c < b < d or c < a < d < b
                        for i, (a, b) in enumerate(pairs) for c, d in pairs[i + 1:])
        partner = {}
        for left, right in fixed_by_pattern[pattern] + tuple((2 * a, 2 * b) for a, b in pairs):
            assert left not in partner and right not in partner
            partner[left], partner[right] = right, left
        assert set(partner) == set(range(24))
        remaining, cycles, orientation = set(range(12)), [], crossings
        while remaining:
            first = min(remaining)
            incoming, cycle = 2 * first, []
            while True:
                vertex = incoming // 2
                assert vertex in remaining
                remaining.remove(vertex)
                cycle.append(vertex)
                outgoing = incoming ^ 1
                following = partner[outgoing]
                orientation += int(outgoing > following)
                incoming = following
                if incoming == 2 * first:
                    break
            cycles.append(tuple(cycle))
        order = tuple(vertex for cycle in cycles for vertex in cycle)
        result.append(((-1) ** orientation, tuple(cycles), order))
    assert len(result) == 945
    return tuple(result)


def identity(letters, pattern):
    assert len(letters) == 12
    parity = [int(len(theta) % 2 == 0) for a, b, theta in letters]
    raw = Counter()
    for coefficient, cycles, order in contraction_inventory(pattern):
        koszul = sum(parity[left] * parity[right]
                     for i, left in enumerate(order) for right in order[i + 1:] if left > right)
        word = tuple(tuple(letters[vertex] for vertex in cycle) for cycle in cycles)
        sign, canonical = replay.native.canonical(word)
        if sign:
            raw[canonical] += coefficient * sign * (-1) ** koszul
    raw = {word: coefficient for word, coefficient in raw.items() if coefficient}
    return replay.rational.highest(raw, replay.WEIGHT)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (300, 301))
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024**3, 2 * 1024**3))
    started = time.process_time_ns()
    certificate_path = args.work / "first-target-terminal-quotient.json.gz"
    data = json.loads(gzip.decompress(certificate_path.read_bytes()))
    assert data["complete"] and data["prime"] == replay.PRIME
    assert tuple(data["weight"]) == replay.WEIGHT and (data["rank"], data["length"]) == (4, 12)
    assert data["formal_boundary_rank"] == 2602
    assert data["identity_image_rank_lower_bound"] == 58
    assert data["terminal_identity_dimension"] == 63
    for name, claimed in data["pins"].items():
        assert replay.digest(replay.ROOT / name) == claimed
    formal_path = args.work / "independent-formal-minors.json"
    image_path = args.work / "independent-identity-minor.json"
    formal = json.loads(formal_path.read_text())
    images = json.loads(image_path.read_text())
    assert formal["complete"] and formal["formal_middle_cohomology_dimension"] == 0
    assert (formal["incoming_rank_lower_bound"], formal["outgoing_rank_lower_bound"]) == (10589, 2602)
    assert formal["pins"]["checker"] == replay.digest(Path(__file__).with_name("verify_first_formal_minors.py"))
    assert formal["pins"]["independent_differential"] == replay.digest(replay.literal.__file__)
    assert images["complete"] and images["image_rank_lower_bound"] == 58
    assert images["minor_determinant"] == 363477
    assert images["checker_sha256"] == replay.digest(Path(__file__).with_name("finalize_first_identity_images.py"))
    assert images["coefficient_replay_code_sha256"] == replay.digest(replay.__file__)
    assert images["portable_certificate_sha256"] == replay.digest(args.work / "first-target-identity-images.json.gz")
    assert images["coefficient_replay_sha256"] == replay.digest(args.work / "independent-identity-images.json")
    assert len(data["recipes"]) == len(data["identities"]) == 5
    identities, term_counts = [], []
    for index, recipe in enumerate(data["recipes"]):
        letters = tuple((a, b, tuple(theta)) for a, b, theta in recipe["letters"])
        assert all(a + b + len(theta) == 1 for a, b, theta in letters)
        row = identity(letters, recipe["pattern"])
        assert replay.native.export_rows([row])[0] == data["identities"][index]
        replay.check_weight(row, 12)
        assert all(not replay.literal.raising_literal(row, operator) for operator in (1, 2, 3))
        assert not replay.native.q(row)
        identities.append(row)
        term_counts.append(len(row))
        print(json.dumps({"stage": "independent_terminal_identity", "verified": index + 1,
                          "pattern": recipe["pattern"], "terms": len(row)}), flush=True)
        replay.native.canonical.cache_clear()
        replay.literal.canonical_literal.cache_clear()
    source_path = args.work / "highest-Y11.pkl.gz"
    assert formal["pins"]["highest-Y11.pkl.gz"] == replay.digest(source_path)
    with gzip.open(source_path, "rb") as stream:
        source = pickle.load(stream)["rows"]
    original_formal = json.loads((args.work / "formal-Y11.json").read_text())
    assert formal["pins"]["formal-Y11.json"] == replay.digest(args.work / "formal-Y11.json")
    source_ids = data["formal_boundary_source_ids"]
    assert source_ids == original_formal["minor"]["rows"]
    assert len(source_ids) == len(set(source_ids)) == 2602
    boundary_rows = [replay.native.q(source[index]) for index in source_ids]
    assert all(not replay.native.q(row) for row in boundary_rows)
    del source
    boundary_words = sorted({word for row in boundary_rows for word in row})
    assert len(boundary_words) == formal["outgoing_native_words"] == 21216
    columns = [replay.native.decoded(word) for word in data["native_coordinate_words"]]
    assert len(columns) == len(set(columns)) == 2607
    assert columns[:2602] == [boundary_words[index] for index in original_formal["minor"]["columns"]]
    lookup = {word: index for index, word in enumerate(columns)}
    matrix = nmod_mat(2607, 2607, replay.PRIME)
    for index, row in enumerate(boundary_rows + identities):
        for word, coefficient in row.items():
            if word in lookup:
                matrix[index, lookup[word]] = int(coefficient) % replay.PRIME
    actual = int(matrix.det())
    assert actual == data["joint_determinant"] == 457769
    assert data["joint_rank_lower_bound"] == 2607
    # Complete dimensions use the already pinned native character machinery.
    # They are shared structural input, independently recomputed here.
    finite_middle = sum(replay.native.dimensions(replay.WEIGHT, 11, 4).values())
    formal_terminal = sum(replay.native.dimensions(replay.WEIGHT, 12, 6).values())
    finite_terminal = sum(replay.native.dimensions(replay.WEIGHT, 12, 4).values())
    assert (finite_middle, formal_terminal, finite_terminal) == (13035, 2620, 2557)
    identity_middle = formal["formal_middle_dimension"] - finite_middle
    identity_terminal = formal_terminal - finite_terminal
    assert (identity_middle, identity_terminal) == (156, 63)
    intersection_upper = formal["outgoing_rank_lower_bound"] + identity_terminal - 2607
    identity_image_lower = images["image_rank_lower_bound"]
    assert intersection_upper == identity_image_lower == 58
    identity_cycles = identity_middle - identity_image_lower
    finite_incoming = formal["incoming_rank_lower_bound"] - identity_cycles
    finite_outgoing = formal["outgoing_rank_lower_bound"] - identity_image_lower
    assert (identity_cycles, finite_incoming, finite_outgoing) == (98, 10491, 2544)
    assert finite_middle - finite_incoming - finite_outgoing == 0
    result = {"schema": "independent-complete-sp4-first-target-vanishing-v1", "complete": True,
              "checker_sha256": replay.digest(__file__), "shared_replay_helper_sha256": replay.digest(replay.__file__),
              "rational_projector_sha256": replay.digest(replay.rational.__file__),
              "source_certificate_sha256": replay.digest(certificate_path),
              "independent_formal_receipt_sha256": replay.digest(formal_path),
              "independent_identity_image_receipt_sha256": replay.digest(image_path),
              "production_pins": data["pins"], "prime": replay.PRIME,
              "all_five_pfaffian_sources_reconstructed": True, "terminal_identity_term_counts": term_counts,
              "all_terminal_highest_weight_and_closure_equations_exact": True,
              "complete_native_boundary_rows_recomputed": 2602,
              "joint_minor_order": 2607, "joint_minor_determinant": actual,
              "schur_complement_used_by_verifier": False,
              "formal_middle_dimension": formal["formal_middle_dimension"],
              "formal_incoming_rank": formal["incoming_rank_lower_bound"],
              "formal_outgoing_rank": formal["outgoing_rank_lower_bound"],
              "formal_middle_cohomology_dimension": 0,
              "finite_middle_dimension": finite_middle, "identity_middle_dimension": identity_middle,
              "identity_terminal_dimension": identity_terminal, "identity_image_rank": identity_image_lower,
              "boundary_terminal_identity_intersection_dimension": intersection_upper,
              "identity_middle_cycle_dimension": identity_cycles,
              "finite_incoming_rank": finite_incoming, "finite_outgoing_rank": finite_outgoing,
              "finite_middle_cohomology_dimension": 0,
              "finite_terminal_cohomology_dimension": finite_terminal - finite_outgoing,
              "dimension_method": "Pinned exact native character formula, not a sampled rank.",
              "proof": "Formal H11=0. Actual identity images give intersection dimension at least58; the direct joint minor and dim I12=63 give at most58. Thus the intersection and identity-image dimensions are both58. The middle identity cycles have dimension156−58=98. The finite ranks are10589−98=10491 and2602−58=2544; 13035−10491−2544=0.",
              "cpu_seconds": (time.process_time_ns() - started) / 1e9,
              "max_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    replay.save(args.output, result)
    print(json.dumps({key: result[key] for key in ("complete", "joint_minor_determinant", "identity_image_rank",
                     "finite_incoming_rank", "finite_outgoing_rank", "finite_middle_cohomology_dimension", "cpu_seconds", "max_rss_kib")}), flush=True)


if __name__ == "__main__":
    main()
