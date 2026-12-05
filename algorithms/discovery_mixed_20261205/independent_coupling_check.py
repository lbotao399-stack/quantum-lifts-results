#!/usr/bin/env python3
"""Literal replay of the reported mixed-degree cancellations and intersections."""
import argparse
import json
from pathlib import Path
import time

import independent_review as review

HERE = Path(__file__).resolve().parent


def run(root, output):
    start = time.monotonic_ns()
    report = review.old.load(HERE / "COUPLING_REVIEW.json")
    results = []
    for record in report["records"]:
        work = Path(root) / record["task"]
        for name, digest in record["input_sha256"].items():
            assert review.old.sha(work / name) == digest
        data = review.old.load(work / "formal_complex.json.gz")
        source = review.literal.decode_rows(data["bases"][str(record["source_length"])])
        images = [review.literal.q_literal(row) for row in source]
        assert images == review.literal.decode_rows(data["outgoing"])
        degrees = [next(iter({review.native.nferm(word) for word in row})) for row in source]
        exact_ranks = []
        for block in record["source_degree_blocks"]:
            rows = [image for image, degree in zip(images, degrees) if degree == block["source_degree"]]
            rank, _ = review.old.complete_exact_rank(rows)
            assert len(rows) == block["source_dimension"]
            assert rank == block["image_rank_over_Q"]
            exact_ranks.append(rank)
        joint, _ = review.old.complete_exact_rank(images)
        assert joint == record["joint_image_rank_over_Q"]
        assert sum(exact_ranks) - joint == record["two_degree_intersection_dimension"]
        literal_witnesses = []
        for witness in record["explicit_literal_cancellation"]:
            all_coefficients = {}
            for part in witness["parts"]:
                coefficients = dict(part["source_coefficients"])
                assert all(degrees[i] == part["source_degree"] for i in coefficients)
                partial = review.literal.q_literal(review.native.combine(source, coefficients))
                assert bool(partial) == part["partial_Q0_nonzero"]
                assert len(partial) == part["partial_Q0_literal_terms"]
                assert not set(coefficients).intersection(all_coefficients)
                all_coefficients.update(coefficients)
            assert not review.literal.q_literal(review.native.combine(source, all_coefficients))
            literal_witnesses.append(sorted(all_coefficients.items()))
        results.append({"task": record["task"], "separate_ranks": exact_ranks,
                        "joint_rank": joint, "intersection": sum(exact_ranks) - joint,
                        "literal_source_witnesses": literal_witnesses,
                        "formal_complex_sha256": review.old.sha(work / "formal_complex.json.gz")})
    result = {"passed": True, "method": "Separate literal Q0 applied to whole source combinations; independent component FLINT rational ranks",
              "records": results, "coupling_report_sha256": review.old.sha(HERE / "COUPLING_REVIEW.json"),
              "checker_sha256": review.old.sha(__file__), "wall_ns": time.monotonic_ns() - start}
    Path(output).write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=HERE / "COUPLING_INDEPENDENT_CHECK.json")
    args = parser.parse_args()
    run(args.packet_root, args.output)
