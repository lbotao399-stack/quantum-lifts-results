#!/usr/bin/env python3
"""Authenticate the frozen F4 packet and one explicitly reviewed supplement.

This is a byte-integrity check, not a proof or score validator. It neither
writes manifests nor changes Git references, the index, or the working tree.
See VERSIONED_PUBLICATION.md for the fixed history needed by a shallow clone.
"""
import argparse
import ast
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import stat
import subprocess
import sys

BASELINE_COMMIT = "52a3cf5abfe0decd9d88fd12784b05582e18f82a"
PACKET = "algorithms/f4_complete_source_20261124"
ORIGINAL_MANIFEST = {
    "path": "publication_manifest.json", "bytes": 38692,
    "sha256": "befd9f71110af0fefe67dc665e6660ef7e50d85b0a82b2c401632b86ffd24d60",
}
REVISED_PATHS = (
    "D04_STATUS.md", "seventh_minimal_scalar.py", "seventh_mixed_dual.py",
    "seventh_mixed_square.py",
)
ADDED_PATHS = (
    "data/seventh-mixed/dotted-spin.json",
    "data/seventh-mixed/minimal-fifth-direct.json",
    "data/seventh-mixed/minimal-fifth-kernel.json",
    "data/seventh-mixed/minimal-fifth-minor.json",
    "data/seventh-mixed/minimal-fifth.json.gz",
    "data/seventh-mixed/minimal-sixth-direct.json",
    "data/seventh-mixed/minimal-sixth-minor.json",
    "data/seventh-mixed/minimal-sixth.json.gz",
    "data/seventh-mixed/sextic-0013-direct.json",
    "data/seventh-mixed/sextic-0013-minor.json",
    "data/seventh-mixed/sextic-0013.json.gz",
    "data/seventh-spectators/bracket-derivatives-review.json",
    "data/seventh-spectators/bracket-derivatives.json",
    "data/seventh-spectators/nested-derivatives-review.json",
    "data/seventh-spectators/nested-derivatives.json",
    "review_seventh_bracket_derivatives.py",
    "review_seventh_nested_derivatives.py",
    "seventh_bracket_derivatives.py", "seventh_dotted_spin.py",
    "seventh_extremal_kernel.py", "seventh_nested_derivatives.py",
    "seventh_transpose_rows.py", "seventh_ward_polynomial.cpp",
    "seventh_ward_polynomial.py",
)


class VerificationError(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise VerificationError(message)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "Duplicate JSON key: " + key)
        result[key] = value
    return result


def read_json(raw):
    return json.loads(raw, object_pairs_hook=unique_object)


def check_path(value):
    require(isinstance(value, str) and bool(value), "A file path must be nonempty text")
    parsed = PurePosixPath(value)
    require(bool(parsed.parts) and not parsed.is_absolute() and value == parsed.as_posix()
            and all(part not in (".", "..", "__pycache__") for part in parsed.parts)
            and "\\" not in value and all(ord(character) >= 32 for character in value),
            "Noncanonical or excluded file path: " + repr(value))
    return value


def check_record(record, with_commit=False):
    keys = {"path", "bytes", "sha256"} | ({"commit"} if with_commit else set())
    require(isinstance(record, dict) and set(record) == keys, "Unexpected file-record fields")
    check_path(record["path"])
    require(type(record["bytes"]) is int and record["bytes"] >= 0, "Invalid byte count")
    require(isinstance(record["sha256"], str)
            and re.fullmatch(r"[0-9a-f]{64}", record["sha256"]), "Invalid SHA-256 pin")
    if with_commit:
        require(isinstance(record["commit"], str)
                and re.fullmatch(r"[0-9a-f]{40}", record["commit"]), "Invalid immutable commit")
    return record


def record_map(records):
    require(isinstance(records, list), "Expected a file-record list")
    result = {}
    for record in records:
        check_record(record)
        require(record["path"] not in result, "Duplicate file record: " + record["path"])
        result[record["path"]] = record
    require(list(result) == sorted(result), "File records must be sorted by path")
    return result


def authenticate(raw, record, label):
    require(len(raw) == record["bytes"] and digest(raw) == record["sha256"],
            "Byte count or SHA-256 differs from the explicit pin: " + label)


def git(repository, *arguments):
    environment = dict(os.environ)
    environment["GIT_NO_REPLACE_OBJECTS"] = "1"
    completed = subprocess.run(
        ["git", "--no-replace-objects", "-C", str(repository), *arguments],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=environment,
    )
    require(completed.returncode == 0,
            "Pinned Git object unavailable or unreadable. Follow the explicit read-only "
            "history-fetch instructions in VERSIONED_PUBLICATION.md. Git said: "
            + completed.stderr.decode("utf-8", errors="replace").strip())
    return completed.stdout


def blob(repository, commit, path):
    return git(repository, "cat-file", "blob", commit + ":" + path)


def historical_packet(repository):
    raw_manifest = blob(repository, BASELINE_COMMIT, PACKET + "/publication_manifest.json")
    authenticate(raw_manifest, ORIGINAL_MANIFEST, "frozen publication_manifest.json")
    manifest = read_json(raw_manifest)
    require(manifest["schema"] == "f4-permitted-public-packet-v1"
            and manifest["manifest_self_digest_excluded"] is True,
            "Unexpected original manifest schema")
    files = record_map(manifest["files"])
    require(len(files) == 62 and "publication_manifest.json" not in files,
            "The original packet must have exactly 62 payload files")
    tree_files = set()
    tree = git(repository, "ls-tree", "-r", "-z", BASELINE_COMMIT, "--", PACKET)
    for entry in tree.split(b"\0"):
        if not entry:
            continue
        metadata, path = entry.split(b"\t", 1)
        mode, kind, _ = metadata.split()
        require(kind == b"blob" and mode in (b"100644", b"100755"),
                "The historical packet contains a nonregular entry")
        name = path.decode("utf-8")
        require(name.startswith(PACKET + "/"), "Historical path leaves the packet")
        tree_files.add(name[len(PACKET) + 1:])
    require(tree_files == set(files) | {"publication_manifest.json"},
            "The historical Git tree differs from the original exact inventory")
    contents = {}
    for path, record in files.items():
        raw = blob(repository, BASELINE_COMMIT, PACKET + "/" + path)
        authenticate(raw, record, BASELINE_COMMIT + ":" + PACKET + "/" + path)
        contents[path] = raw
    allowed_assignments = [node for node in ast.parse(contents["publication.py"]).body
                           if isinstance(node, ast.Assign)
                           and any(isinstance(target, ast.Name) and target.id == "ALLOWED"
                                   for target in node.targets)]
    require(len(allowed_assignments) == 1, "Original publication.py lacks its unique ALLOWED tuple")
    allowed = ast.literal_eval(allowed_assignments[0].value)
    require(isinstance(allowed, tuple) and len(allowed) == 62 and set(allowed) == set(files),
            "The original script and manifest have different allowlists")
    return manifest, files, contents


def original_public_inputs(repository, manifest, contents):
    numerical = read_json(contents["survival_input_manifest.json"])
    dependencies = read_json(contents["proof_dependencies.json"])
    require(numerical["repository"] == manifest["public_input_repository"]
            == "lbotao399-stack/quantum-lifts-results", "Unexpected public input repository")
    unique = {}
    for source in numerical["files"] + dependencies["inputs"]:
        record = {key: source[key] for key in ("commit", "path", "bytes", "sha256")}
        check_record(record, with_commit=True)
        key = record["commit"], record["path"]
        require(key not in unique or unique[key] == record, "Conflicting original input pins")
        unique[key] = record
    records = [unique[key] for key in sorted(unique)]
    require(records == manifest["public_inputs"] and len(records) == manifest["input_file_count"] == 100
            and sum(record["bytes"] for record in records) == manifest["input_bytes"] == 2724659,
            "The original 100 public input pins do not agree")
    for record in records:
        authenticate(blob(repository, record["commit"], record["path"]), record,
                     record["commit"] + ":" + record["path"])
    separate = check_record(manifest["seventh_minimal_input"], with_commit=True)
    authenticate(blob(repository, separate["commit"], separate["path"]), separate,
                 separate["commit"] + ":" + separate["path"])
    return records, separate


def reviewed_inventory(supplement, frozen):
    require(isinstance(supplement, dict) and set(supplement) == {
        "schema", "baseline_commit", "packet_directory", "original_manifest",
        "additions", "revisions", "current_files", "scope",
    }, "Unexpected supplement fields")
    require(supplement["schema"] == "f4-publication-supplement-v1"
            and supplement["baseline_commit"] == BASELINE_COMMIT
            and supplement["packet_directory"] == PACKET
            and supplement["original_manifest"] == ORIGINAL_MANIFEST
            and supplement["scope"] == "mechanical-publication-integrity-only",
            "The supplement attempts to change its frozen baseline or verification scope")
    additions = record_map(supplement["additions"])
    require(set(additions) == set(ADDED_PATHS) and len(additions) == 24,
            "The supplement must enumerate exactly the 24 reviewed additions")
    require(not (set(additions) & set(frozen)), "An addition replaces an original file")
    revisions = supplement["revisions"]
    require(isinstance(revisions, list), "Expected an explicit revision list")
    revised = {}
    for record in revisions:
        require(isinstance(record, dict) and set(record) == {"path", "before", "after"},
                "Unexpected revision fields")
        path = check_path(record["path"])
        require(path in REVISED_PATHS and path not in revised, "Unauthorized or duplicate revision: " + path)
        require(all(isinstance(record[side], dict) and set(record[side]) == {"bytes", "sha256"}
                    for side in ("before", "after")), "Unexpected revision pin fields: " + path)
        before = check_record({"path": path, **record["before"]})
        after = check_record({"path": path, **record["after"]})
        require(before == frozen[path], "Revision does not retain the original pin: " + path)
        require(after != before, "A revision must record different reviewed bytes: " + path)
        revised[path] = after
    require(list(revised) == sorted(REVISED_PATHS),
            "The supplement must list exactly the four reviewed revisions in path order")
    expected = dict(frozen)
    expected.update(additions)
    expected.update(revised)
    expected["publication_manifest.json"] = ORIGINAL_MANIFEST
    current = record_map(supplement["current_files"])
    require(current == expected and len(current) == 87,
            "The complete current inventory differs from the frozen packet plus explicit changes")
    return current


def check_working_packet(repository, inventory):
    packet = repository
    for part in PurePosixPath(PACKET).parts:
        packet = packet / part
        require(not packet.is_symlink() and packet.is_dir(), "Packet directory missing or symlinked: " + str(packet))
    actual = set()
    for directory, subdirectories, names in os.walk(packet, followlinks=False):
        subdirectories[:] = sorted(name for name in subdirectories if name != "__pycache__")
        for name in subdirectories:
            require(not (Path(directory) / name).is_symlink(), "Symlinked packet directory: " + name)
        for name in sorted(names):
            if name == "__pycache__":
                continue
            path = Path(directory) / name
            require(stat.S_ISREG(path.lstat().st_mode), "Nonregular packet file: " + str(path))
            relative = path.relative_to(packet).as_posix()
            actual.add(relative)
    require(actual == set(inventory),
            "Current packet inventory mismatch: " + json.dumps({
                "missing_files": sorted(set(inventory) - actual),
                "unlisted_files": sorted(actual - set(inventory)),
            }, sort_keys=True))
    for relative, record in inventory.items():
        authenticate((packet / relative).read_bytes(), record, PACKET + "/" + relative)


def verify(repository, supplement_path):
    require(not supplement_path.is_symlink(), "The supplement must be a regular file")
    supplement_raw = supplement_path.read_bytes()
    supplement = read_json(supplement_raw)
    manifest, frozen, contents = historical_packet(repository)
    inventory = reviewed_inventory(supplement, frozen)
    check_working_packet(repository, inventory)
    inputs, separate = original_public_inputs(repository, manifest, contents)
    return {
        "passed": True, "schema": "f4-versioned-publication-verification-v1",
        "scope": "mechanical-publication-integrity-only", "scientific_gate_award": False,
        "baseline_commit": BASELINE_COMMIT, "original_manifest_sha256": ORIGINAL_MANIFEST["sha256"],
        "frozen_payload_files_authenticated": len(frozen),
        "original_public_input_files_authenticated": len(inputs),
        "original_public_input_bytes_authenticated": sum(record["bytes"] for record in inputs),
        "separate_seventh_minimal_input_authenticated": separate,
        "explicit_additions": len(ADDED_PATHS), "explicit_revisions": len(REVISED_PATHS),
        "complete_current_files_authenticated": len(inventory),
        "ignored_path_components": ["__pycache__"],
        "supplement_sha256": digest(supplement_raw),
        "checker_sha256": digest(Path(__file__).read_bytes()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--manifest", type=Path,
                        default=Path(__file__).with_name("f4-publication-supplement.json"))
    args = parser.parse_args()
    try:
        result = verify(args.repository.resolve(), args.manifest.absolute())
    except (VerificationError, OSError, KeyError, TypeError, SyntaxError, ValueError) as error:
        print(json.dumps({"passed": False, "error": str(error)}, sort_keys=True))
        return 1
    print(json.dumps(result, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
