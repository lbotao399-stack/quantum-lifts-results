"""Materialize pinned source CODE only; no scientific answer data is allowed."""
import hashlib
import json
import shutil
import subprocess
from pathlib import Path

SOURCE = "9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9"
RUNTIME = "082be7070d207e2cdecfd0a91b03d5e014fd303d"
PREFIX = "algorithms/su3_independent_prime_20261118/runtime"
CODE = {".py", ".cpp", ".hpp", ".h"}


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def materialize(repo, work):
    root = work / "code"
    root.mkdir(parents=True, exist_ok=True)
    requests = []
    for commit, prefix in ((RUNTIME, PREFIX), (SOURCE, "algorithms/dual_singlets_20261118/mixed_incoming.py")):
        for line in git(repo, "ls-tree", "-r", commit, prefix).decode().splitlines():
            header, name = line.split("\t", 1)
            mode, kind, blob = header.split()
            if kind == "blob" and Path(name).suffix in CODE:
                requests.append((commit, name, blob))
    manifest = []
    for commit, name, blob in requests:
        candidate = repo / name
        data = candidate.read_bytes() if candidate.is_file() else b""
        digest = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
        if digest != blob:
            data = git(repo, "cat-file", "blob", blob)
        assert hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest() == blob
        target = root / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
        manifest.append(dict(commit=commit, path=name, git_blob=blob, sha256=hashlib.sha256(data).hexdigest()))
    assert all(path.suffix in CODE for path in root.rglob("*") if path.is_file())
    (work / "source_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return root
