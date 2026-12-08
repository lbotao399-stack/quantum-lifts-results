"""Re-evaluate every selected coefficient by a different contraction path."""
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
BANK = HERE.parent / "f4_native_checkpoint_20261204/albert_bank/candidates.json"
KEYS = ("scalar", "gradient", "middle_preimage", "right_preimage")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", type=Path, required=True)
    parser.add_argument("--rows", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--kind", choices=("four", "six"), required=True)
    parser.add_argument("--library", type=Path, help="Compiled half_oracle.cpp for six cubics")
    parser.add_argument("--part", type=int, default=0)
    parser.add_argument("--parts", type=int, default=1)
    args = parser.parse_args()
    if not 0 <= args.part < args.parts:
        parser.error("Invalid worker partition")
    register = json.loads((HERE / "registration.json").read_text())
    bank_raw = BANK.read_bytes()
    if hashlib.sha256(bank_raw).hexdigest() != register["input_bank_sha256"]:
        raise ValueError("Candidate bank changed")
    bank = json.loads(bank_raw)
    seeds = register["point_seeds"]
    if args.kind == "four":
        from scipy.sparse import eye
        from six_cubic import CrossedEvaluation
        # The four-cubic scalar contracts matching arms directly.
        engine = CrossedEvaluation(seeds, 1009)
        engine.exchange = engine.exchange_transpose = eye(676, format="csr")
    else:
        from six_integer import IntegerCrossing
        if args.library is None:
            parser.error("The six-cubic replay needs --library")
        engine = IntegerCrossing(seeds, args.library)
    selected = [row_id for kind, row_id in json.loads(args.certificate.read_bytes())["added"]
                if kind == args.kind][args.part::args.parts]
    args.out.mkdir(parents=True, exist_ok=True)
    for row_id in selected:
        key = f"{args.kind}-{row_id:04d}"
        expected_file = args.rows / (key + ".npz")
        values = engine.evaluate(bank["candidates"][row_id], bank["half_patterns"])
        digests = {}
        with np.load(expected_file, allow_pickle=False) as expected:
            for field in KEYS:
                rebuilt = np.stack([x[field] for x in values]).astype("<u2")
                if not np.array_equal(rebuilt, expected[field]):
                    raise ValueError(f"{key} {field} differs from native replay")
                digests[field] = hashlib.sha256(rebuilt.tobytes()).hexdigest()
        (args.out / (key + ".json")).write_text(json.dumps(digests, sort_keys=True) + "\n")
        print(key, flush=True)


if __name__ == "__main__":
    main()
