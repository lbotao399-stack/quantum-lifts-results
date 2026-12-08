"""Authenticate and optionally reassemble a complete split checkpoint archive."""
import argparse
from hashlib import sha256
import io
import json
from pathlib import Path, PurePosixPath
import tarfile


def safe_name(name):
    path = PurePosixPath(name)
    if path.is_absolute() or not path.parts or any(part in ("", ".", "..") for part in path.parts):
        raise ValueError("unsafe archive member")
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parts", type=Path)
    parser.add_argument("--destination", type=Path)
    args = parser.parse_args()
    manifest = json.loads((args.parts / "MANIFEST.json").read_text())
    chunks = []
    for row in manifest["parts"]:
        name = safe_name(row["file"])
        if len(name.parts) != 1:
            raise ValueError("an archive part must be a plain filename")
        raw = (args.parts / row["file"]).read_bytes()
        if len(raw) != row["bytes"] or sha256(raw).hexdigest() != row["sha256"]:
            raise ValueError("archive part failed authentication")
        chunks.append(raw)
    archive = b"".join(chunks)
    if sha256(archive).hexdigest() != manifest["archive_sha256"] or len(archive) != manifest["archive_bytes"]:
        raise ValueError("complete archive failed authentication")
    files = {}
    with tarfile.open(fileobj=io.BytesIO(archive), mode="r:gz") as tar:
        for member in tar:
            safe_name(member.name)
            if member.name in files or member.name not in manifest["files"]:
                raise ValueError("unlisted or duplicated archive member")
            if member.isfile():
                raw = tar.extractfile(member).read()
            elif member.islnk():
                safe_name(member.linkname)
                if member.linkname not in files:
                    raise ValueError("hard link must target an already authenticated member")
                raw = files[member.linkname]
            else:
                raise ValueError("only literal files and authenticated content duplicates are permitted")
            expected = manifest["files"][member.name]
            if len(raw) != expected["bytes"] or sha256(raw).hexdigest() != expected["sha256"]:
                raise ValueError("reassembled file failed authentication: " + member.name)
            files[member.name] = raw
    if set(files) != set(manifest["files"]):
        raise ValueError("archive does not contain every declared file")
    if args.destination is not None:
        root = args.destination.resolve()
        for name, raw in files.items():
            target = root.joinpath(*PurePosixPath(name).parts)
            if not target.resolve().is_relative_to(root):
                raise ValueError("destination path escapes its root")
            if target.exists() and target.read_bytes() != raw:
                raise ValueError("refusing to overwrite a different existing file: " + name)
        for name, raw in files.items():
            target = root.joinpath(*PurePosixPath(name).parts)
            target.parent.mkdir(parents=True, exist_ok=True)
            if not target.exists():
                target.write_bytes(raw)
    print(json.dumps({"passed": True, "archive_sha256": manifest["archive_sha256"],
        "parts": len(manifest["parts"]), "reassembled_files": len(files),
        "complete_file_bytes": sum(len(raw) for raw in files.values()),
        "destination_written": args.destination is not None}), flush=True)


if __name__ == "__main__":
    main()
