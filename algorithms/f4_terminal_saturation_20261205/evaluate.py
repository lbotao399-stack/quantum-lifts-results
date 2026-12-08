"""Evaluate a registered group of native F4 rows, resumable by row."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
ALGORITHMS = HERE.parent
REGISTER = json.loads((HERE / "registration.json").read_text())
sys.path.insert(0, str(ALGORITHMS / "f4_tensor_independent_20261205"))
from oracle_right import IntegerRightOracle


def read_pinned(path, key):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != REGISTER[key]:
        raise ValueError(f"Input digest mismatch for {path.name}")
    return data


def save_row(target, kind, row_id, values):
    data = {key: np.stack([v[key] for v in values]).astype("<u2")
            for key in ("scalar", "gradient", "middle_preimage", "right_preimage")}
    data["candidate_id"] = row_id
    data["kind"] = kind
    temporary = target.with_suffix(".tmp")
    with temporary.open("wb") as stream:
        np.savez_compressed(stream, **data)
    temporary.replace(target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=("four", "six"))
    parser.add_argument("start", type=int)
    parser.add_argument("stop", type=int, help="Exclusive")
    parser.add_argument("--step", type=int, default=1)
    parser.add_argument("--library", type=Path, help="Compiled frozen integer oracle for four cubics")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    minimum, maximum = (48, 192) if args.kind == "four" else (0, 128)
    if not minimum <= args.start < args.stop <= maximum or args.step < 1:
        parser.error("Range outside the finite registration")
    bank_dir = ALGORITHMS / "f4_native_checkpoint_20261204/albert_bank"
    bank = json.loads(read_pinned(bank_dir / "candidates.json", "input_bank_sha256"))
    read_pinned(bank_dir / "cubic.json", "cubic_sha256")
    read_pinned(ALGORITHMS / "f4_resume_20261204/native26.json.gz", "native26_sha256")
    seeds = REGISTER["point_seeds"]
    if args.kind == "four":
        if args.library is None:
            parser.error("The four-cubic run needs --library")
        engine = IntegerRightOracle(args.library, REGISTER["field_for_rank_witness"])
        def at_points(candidate):
            return [engine.evaluate(seed, candidate, bank["half_patterns"]) for seed in seeds]
    else:
        from six_cubic import CrossedEvaluation
        engine = CrossedEvaluation(seeds, REGISTER["field_for_rank_witness"])
        def at_points(candidate):
            return engine.evaluate(candidate, bank["half_patterns"])
    args.out.mkdir(parents=True, exist_ok=True)
    for row_id in range(args.start, args.stop, args.step):
        if (args.out / ("stop-" + args.kind)).is_file():
            break
        target = args.out / f"{args.kind}-{row_id:04d}.npz"
        if not target.exists():
            candidate = bank["candidates"][row_id]
            if candidate["id"] != row_id:
                raise ValueError("Unexpected bank order")
            save_row(target, args.kind, row_id, at_points(candidate))
        print(f"{args.kind} {row_id}", flush=True)


if __name__ == "__main__":
    main()
