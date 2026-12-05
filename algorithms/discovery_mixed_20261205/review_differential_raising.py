#!/usr/bin/env python3
"""Check every raising equation on already independently verified Q0 maps."""
import argparse
import json
from pathlib import Path
import time

import independent_review as independent

HERE = Path(__file__).resolve().parent


def run(packets, output):
    start, cpu = time.monotonic_ns(), time.process_time_ns()
    records = []
    for directory in packets:
        directory = Path(directory)
        replay = independent.old.load(directory / "independent_review.json")
        assert replay["passed"]
        data_path = directory / "formal_complex.json.gz"
        digest = independent.old.sha(data_path)
        assert digest == replay["packet_sha256"]["formal_complex.json.gz"]
        data = independent.old.load(data_path)
        images = independent.literal.decode_rows(data["outgoing"])
        equations = 0
        for image in images:
            for operator in (1, 2, 3):
                assert not independent.literal.raising_literal(image, operator)
                equations += 1
        records.append({"task": directory.name, "source_rows": len(images),
                        "complete_raising_equations": equations,
                        "formal_complex_sha256": digest,
                        "independent_review_sha256": independent.old.sha(directory / "independent_review.json")})
    result = {"passed": True, "method": "All two flavour and one dotted raising equations on every complete literal Q0 source image; existing independent literal implementation",
              "records": records, "total_raising_equations": sum(r["complete_raising_equations"] for r in records),
              "checker_sha256": independent.old.sha(__file__),
              "literal_raising_sha256": independent.old.sha(independent.literal.__file__),
              "wall_ns": time.monotonic_ns() - start, "parent_cpu_ns": time.process_time_ns() - cpu}
    Path(output).write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet", type=Path, nargs="+", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    run(args.packet, args.output)
