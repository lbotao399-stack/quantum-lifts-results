"""Regenerate the complete SO(11) source action with durable exact receipts.

This is an instrumented replay of the pinned production kernel, not an
independent implementation of that kernel. Historical forward results are
used only in assertions after each fresh calculation. The archived dual
inputs are verified separately. Python assertions must be on.
"""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import gzip
import hashlib
import importlib
import json
from multiprocessing import get_context
from pathlib import Path
import resource
import sys
import time


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if not __debug__ or args.workers < 1:
        parser.error("Assertions and at least one worker are required")
    source = args.source_dir.resolve()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(source))
    replay = importlib.import_module("replay_forward")
    started = time.monotonic()
    case = json.loads(gzip.decompress((source / "second.json.gz").read_bytes()))["cases"]["11"]
    expected = json.loads(gzip.decompress((source / "forward.json.gz").read_bytes()))
    basis, replay.LOOKUP, replay.SCORES = replay.targets(6, case["dual"])
    replay.SUPPORT = replay.predecessors(set(replay.LOOKUP) | set(replay.SCORES))
    assert len(replay.SUPPORT) == 109525
    assert len(basis) == 257
    # Encode with the same declared five letters; this hash freezes the fresh
    # complete inverse-support enumeration before any coefficient is read.
    from orthogonal_glueball_third_pair import encode
    support_data = json.dumps([encode(w) for w in replay.SUPPORT], separators=(",", ":")) + "\n"
    support_hash = hashlib.sha256(support_data.encode()).hexdigest()
    (output / "source_support.json.gz").write_bytes(gzip.compress(support_data.encode(), mtime=0))
    splits = [(i, min(i + 70, len(replay.SUPPORT))) for i in range(0, len(replay.SUPPORT), 70)]
    assert len(splits) == 1565
    print(json.dumps({"leading_words": len(replay.SUPPORT), "commuting_coordinates": len(basis),
                      "source_support_sha256": support_hash, "chunks": len(splits)}), flush=True)
    total = Counter()
    score = Fraction()
    contributing_rows = 0
    nonzero_coefficients = 0
    with (output / "chunks.jsonl").open("w") as log:
        with ProcessPoolExecutor(args.workers, mp_context=get_context("fork")) as pool:
            for number, (old, fresh) in enumerate(zip(expected["chunks"], pool.map(replay.contract, splits), strict=True), 1):
                counts, first, third = fresh
                assert counts == old[:4], (number, counts, old[:4])
                total.update(first)
                score += third
                contributing_rows += counts[2]
                nonzero_coefficients += counts[3]
                row = {"range_and_counts": counts,
                       "first_coordinates": [[int(i), str(v)] for i, v in sorted(first.items()) if v],
                       "uncorrected_third": str(third)}
                log.write(json.dumps(row, separators=(",", ":")) + "\n")
                log.flush()
                if number % 25 == 0 or number == len(splits):
                    print(json.dumps({"completed_chunks": number, "total_chunks": len(splits),
                                      "processed_leading_words": counts[1],
                                      "seconds": round(time.monotonic() - started, 2)}), flush=True)
    trace = [str(total[i]) for i in range(len(basis))]
    assert trace == expected["first_trace"]
    assert score == Fraction(expected["third_before_finite_correction"])
    orbit = (replay.fmpq_mat([trace]) * replay.matrix(6)).tolist()[0]
    assert [str(v) for v in orbit] == expected["first_Cartan"]
    receipt = {"verified": True, "source_leading_words": len(replay.SUPPORT),
               "source_support_sha256": support_hash,
               "commuting_coordinates": len(basis), "chunks": len(splits),
               "contributing_source_rows": contributing_rows,
               "nonzero_pfaffian_coefficients": nonzero_coefficients,
               "first_trace": trace, "first_Cartan": [str(v) for v in orbit],
               "third_before_finite_correction": str(score),
               "seconds": round(time.monotonic() - started, 3),
               "workers": args.workers,
               "maxrss_children_kib": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
               "chunks_sha256": hashlib.sha256((output / "chunks.jsonl").read_bytes()).hexdigest(),
               "scope": "Fresh complete production-kernel replay; expected values used only for comparisons."}
    (output / "result.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({k: v for k, v in receipt.items() if k not in ("first_trace", "first_Cartan")}), flush=True)


if __name__ == "__main__":
    main()
