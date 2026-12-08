"""Explain publication drift without changing the frozen F4 public manifest."""
import argparse
import ast
from hashlib import sha256
import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
BASELINE = "52a3cf5abfe0decd9d88fd12784b05582e18f82a"
REVIEWED = "5d25d68cb6f429dbe7dd91bab70d427ce432848e"
PREFIX = "algorithms/f4_complete_source_20261124/"


def blob(commit, path):
    return subprocess.check_output(["git", "-C", str(ROOT), "show", f"{commit}:{PREFIX}{path}"])


def entry(path, raw):
    return {"path": path, "bytes": len(raw), "sha256": sha256(raw).hexdigest()}


def latest_change(path):
    return subprocess.check_output(["git", "-C", str(ROOT), "log", "-1", "--format=%H",
                                    REVIEWED, "--", PREFIX + path], text=True).strip()


def run():
    manifest_bytes = blob(REVIEWED, "publication_manifest.json")
    if manifest_bytes != blob(BASELINE, "publication_manifest.json"):
        raise ArithmeticError("The frozen baseline manifest itself changed")
    manifest = json.loads(manifest_bytes)
    tree = ast.parse(blob(REVIEWED, "publication.py"))
    allowed = next(ast.literal_eval(node.value) for node in tree.body
                   if isinstance(node, ast.Assign) and
                   any(isinstance(t, ast.Name) and t.id == "ALLOWED" for t in node.targets))
    declared = {e["path"]: e for e in manifest["files"]}
    if set(declared) != set(allowed):
        raise ArithmeticError("The original manifest and allowlist disagree")
    actual = subprocess.check_output(["git", "-C", str(ROOT), "ls-tree", "-r", "--name-only",
                                      REVIEWED, PREFIX], text=True).splitlines()
    actual = {p.removeprefix(PREFIX) for p in actual}
    actual.remove("publication_manifest.json")
    if any(any(part in ("isolated", "HIGHLY_INNOVATIVE", "private") for part in Path(p).parts)
           for p in actual):
        raise ArithmeticError("A forbidden path entered the public packet inventory")
    missing = sorted(set(allowed) - actual)
    added = sorted(actual - set(allowed))
    changed = []
    for path in sorted(allowed):
        baseline = entry(path, blob(BASELINE, path))
        if baseline != declared[path]:
            raise ArithmeticError("The original release does not reproduce its frozen hash: " + path)
        current = entry(path, blob(REVIEWED, path))
        if current != declared[path]:
            changed.append({"path": path, "frozen_commit": BASELINE,
                            "source_revision_commit": latest_change(path),
                            "frozen": declared[path], "reviewed_head": current})
    return {"schema": "f4-publication-drift-audit-v1", "frozen_release_commit": BASELINE,
            "reviewed_head": REVIEWED, "frozen_manifest_sha256": sha256(manifest_bytes).hexdigest(),
            "frozen_release_exactly_authenticated": True, "frozen_files": len(allowed),
            "public_inputs": manifest["input_file_count"], "public_input_bytes": manifest["input_bytes"],
            "missing_allowed_files": missing,
            "unlisted_public_files": [entry(p, blob(REVIEWED, p)) | {"source_revision_commit": latest_change(p)}
                                      for p in added],
            "changed_frozen_entries": changed, "full_checkout_manifest_would_pass": not (missing or added or changed),
            "published_data_modified_by_this_audit": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    result = run()
    if args.write:
        args.write.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k not in ("unlisted_public_files", "changed_frozen_entries")}
                     | {"unlisted_file_count": len(result["unlisted_public_files"]),
                        "changed_frozen_file_count": len(result["changed_frozen_entries"])}, indent=2))
