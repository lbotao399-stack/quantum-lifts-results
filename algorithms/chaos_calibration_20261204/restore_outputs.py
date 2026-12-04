#!/usr/bin/env python3
"""Restore byte-identical raw calibration outputs from the compact archive."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--out",type=Path)
    parser.add_argument("--verify-only",action="store_true")
    args=parser.parse_args()
    assert args.verify_only or args.out is not None,"Supply --out or --verify-only"
    base=Path(__file__).resolve().parent
    manifest=json.loads((base/"RESULTS_MANIFEST.json").read_text())
    if not args.verify_only:
        assert not args.out.exists() or not list(args.out.iterdir()),"Restore destination must be empty"
        args.out.mkdir(parents=True,exist_ok=True)
    restored=0
    total=0
    for entry in manifest["raw_outputs"]:
        name=entry["original_path"]
        assert Path(name).name==name and name not in {".",".."}
        compressed=(base/entry["archive_path"]).read_bytes()
        assert len(compressed)==entry["archive_bytes"]
        assert hashlib.sha256(compressed).hexdigest()==entry["archive_sha256"]
        raw=gzip.decompress(compressed)
        assert len(raw)==entry["original_bytes"]
        assert hashlib.sha256(raw).hexdigest()==entry["original_sha256"]
        if not args.verify_only:
            (args.out/name).write_bytes(raw)
        restored+=1;total+=len(raw)
    print(json.dumps({"outputs_verified":restored,"original_bytes_verified":total,
                      "mode":"verify-only" if args.verify_only else "byte-identical restoration"}))


if __name__=="__main__":
    main()
