"""Complete native F4 seventh-power inputs for the third and fourth pages.

This is a cochain inventory, not a differential-rank computation.  It
uses the unchanged rational Weyl and symmetric-group character engines.
No vector is transformed by a symmetry-selection operator.
"""

import argparse
from contextlib import redirect_stdout
from hashlib import sha256
import json
from pathlib import Path
import resource
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
INPUT = ROOT / "algorithms/f4_complete_source_20261124"
sys.path.insert(0, str(INPUT))
from character_inventory import admitted_types, verify_inputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, choices=(3, 4), required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    if args.out.exists():
        raise FileExistsError("Retain previous outputs; use a fresh destination")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    wall, cpu = time.monotonic_ns(), time.process_time_ns()
    pins = verify_inputs()
    progress = args.out.with_suffix(".progress.jsonl")
    with progress.open("x") as log, redirect_stdout(log):
        record = admitted_types(7, args.order)
    result = {
        "schema": "f4-seventh-complete-higher-source-inventory-v1",
        "arithmetic": "exact integers and rational numbers",
        "scientific_scope": "Complete adjacent cochain dimensions; no differential rank, class representative, positive lift or new gate claim",
        "input_source_commit": "ee4585bc41bc4fd8e2e06567b2e6139b019ab47a",
        "input_driver_sha256": sha256((INPUT / "character_inventory.py").read_bytes()).hexdigest(),
        "input_engines": pins,
        "record": record,
        "progress_sha256": sha256(progress.read_bytes()).hexdigest(),
        "resource_record": {
            "wall_ns": time.monotonic_ns() - wall,
            "processor_ns": time.process_time_ns() - cpu,
            "peak_process_RSS_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        },
        "score_claim": 0,
    }
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({
        "order": args.order,
        "complete_taylor_types": len(record["all_spin_flavour_singlet_taylor_types"]),
        "dimensions": record["full_singlet_dimensions_by_length"],
        "output": str(args.out),
        "resources": result["resource_record"],
    }), flush=True)


if __name__ == "__main__":
    main()
