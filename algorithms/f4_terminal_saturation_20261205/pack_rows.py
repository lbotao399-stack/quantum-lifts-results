"""Pack native coefficients, including completed rows beyond the decisive prefix."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

FIELDS = ("scalar", "gradient", "middle_preimage", "right_preimage")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("rows", "reviews", "certificate", "out"):
        parser.add_argument("--" + flag, required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    cert = json.loads(args.certificate.read_bytes())
    selected = {(kind, n) for kind, n in cert["added"]}
    result = {"layout": ["scalar", "gradient[4,52]", "left_primitive[6,52]", "right_primitive[6,52]"],
              "shape_per_row": [5, 833], "dtype": "<u2", "blocks": [], "replayed": {}}
    for kind in ("four", "six"):
        paths = sorted(args.rows.glob(kind + "-*.npz"))
        for start in range(0, len(paths), 24):
            ids, rows = [], []
            for path in paths[start:start+24]:
                with np.load(path, allow_pickle=False) as row:
                    number = int(row["candidate_id"])
                    if str(row["kind"]) != kind or path.stem != f"{kind}-{number:04d}":
                        raise ValueError("Row metadata mismatch")
                    parts = [row[field].reshape(5, -1) for field in FIELDS]
                    if (kind, number) in selected:
                        expected = json.loads((args.reviews / (path.stem + ".json")).read_text())
                        actual = {name: hashlib.sha256(v.astype("<u2").tobytes()).hexdigest()
                                  for name, v in zip(FIELDS, parts)}
                        if actual != expected:
                            raise ValueError("Independent replay does not match the published row")
                        result["replayed"][path.stem] = actual
                    rows.append(np.concatenate(parts, axis=1))
                    ids.append(number)
            raw = np.stack(rows).astype("<u2").tobytes()
            filename = f"{kind}-{ids[0]:04d}-{ids[-1]:04d}.u16.gz"
            (args.out / filename).write_bytes(gzip.compress(raw, mtime=0))
            result["blocks"].append({"kind": kind, "ids": ids, "file": filename,
                                     "raw_sha256": hashlib.sha256(raw).hexdigest()})
    if len(result["replayed"]) != len(selected):
        raise ValueError("Selected rows are missing independent replays")
    (args.out / "rows.json").write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    (args.out / "minor.json").write_text(json.dumps(cert, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
