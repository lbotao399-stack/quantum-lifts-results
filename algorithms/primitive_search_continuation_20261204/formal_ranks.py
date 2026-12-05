#!/usr/bin/env python3
"""Compute sparse-support-complete rank lower certificates for Sp4 Q0."""
import argparse
import gzip
import json
from pathlib import Path
import pickle
import resource
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native


def run(work, lengths):
    for length in lengths:
        source = work / f"formal-Y{length}.pkl.gz"
        target = work / f"formal-rank-Y{length}.json"
        if target.exists():
            print(json.dumps({"event": "retained_rank", "length": length,
                              "sha256": native.sha256(target)}), flush=True)
            continue
        data = pickle.loads(gzip.decompress(source.read_bytes()))
        started, cpu = time.monotonic_ns(), time.process_time_ns()
        record, matrix, words = native.formal_rank(data["images"], 1000003)
        record.update(length=length, complete_source_dimension=len(data["rows"]),
                      complete_target_word_count=len(words), prime=1000003,
                      source_sha256=native.sha256(source),
                      elapsed_ns=time.monotonic_ns()-started,
                      cpu_ns=time.process_time_ns()-cpu,
                      max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      proof_status="rational_rank_lower_bound_only")
        native.save_json(target, record)
        print(json.dumps({key: value for key, value in record.items()
                          if key not in ("rows", "columns", "components")}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--lengths", type=int, nargs="+", default=[12, 11, 10])
    args = parser.parse_args()
    run(args.work, args.lengths)
