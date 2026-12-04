"""Create deterministic sub-700001-byte archive parts from an explicit allowlist."""
import argparse
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
import tarfile
from time import process_time_ns


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--allowlist", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    started = process_time_ns()
    names = json.loads(args.allowlist.read_text())
    if len(names) != len(set(names)):
        raise ValueError("duplicate allowlist entries")
    files = {}
    buffer = io.BytesIO()
    first_occurrences = {}
    with tarfile.open(fileobj=buffer, mode="w", format=tarfile.PAX_FORMAT) as tar:
        for name in sorted(names):
            relative = Path(name)
            if relative.is_absolute() or ".." in relative.parts:
                raise ValueError("unsafe allowlist entry")
            raw = (args.root / relative).read_bytes()
            digest = sha256(raw).hexdigest()
            files[name] = {"bytes": len(raw), "sha256": digest}
            entry = tarfile.TarInfo(name)
            entry.mode, entry.uid, entry.gid, entry.mtime = 0o644, 0, 0, 0
            entry.uname = entry.gname = ""
            identity = (digest, len(raw))
            if identity in first_occurrences:
                entry.type = tarfile.LNKTYPE
                entry.linkname = first_occurrences[identity]
                tar.addfile(entry)
            else:
                first_occurrences[identity] = name
                entry.size = len(raw)
                tar.addfile(entry, io.BytesIO(raw))
    archive = gzip.compress(buffer.getvalue(), compresslevel=9, mtime=0)
    args.output.mkdir(parents=True, exist_ok=True)
    parts = []
    for index, start in enumerate(range(0, len(archive), 700000)):
        raw = archive[start:start + 700000]
        name = f"part-{index:03d}.bin"
        (args.output / name).write_bytes(raw)
        parts.append({"file": name, "bytes": len(raw), "sha256": sha256(raw).hexdigest()})
    manifest = {"schema": "f4-complete-checkpoint-split-archive-v1", "archive_sha256": sha256(archive).hexdigest(),
                "archive_bytes": len(archive), "part_byte_limit": 700000, "parts": parts, "files": files,
                "complete_file_bytes": sum(row["bytes"] for row in files.values()),
                "scope": "Every declared file is preserved byte for byte; identical contents use authenticated archive hard links only."}
    (args.output / "MANIFEST.json").write_text(json.dumps(manifest, sort_keys=True, indent=2) + "\n")
    receipt = {"schema": "f4-checkpoint-archive-build-receipt-v1", "archive_sha256": manifest["archive_sha256"],
               "archive_bytes": len(archive), "file_count": len(files), "parts": len(parts),
               "max_part_bytes": max(row["bytes"] for row in parts), "packaging_CPU_ns": process_time_ns() - started,
               "allowlist_sha256": sha256(args.allowlist.read_bytes()).hexdigest()}
    (args.output / "build-receipt.json").write_text(json.dumps(receipt, sort_keys=True, indent=2) + "\n")
    print(json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
