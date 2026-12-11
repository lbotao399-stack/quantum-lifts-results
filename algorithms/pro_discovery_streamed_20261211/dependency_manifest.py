"""Full installed-package attestation for a separately frozen discovery engine.

No task is selected, screened or supplied by this module. The Python interpreter,
standard library, kernel and unbundled operating-system libraries are recorded
environment assumptions, distinct from these fully hashed mathematical packages.
"""
from __future__ import annotations

import argparse
import hashlib
from importlib import metadata, util
import json
from pathlib import Path
import platform
import sys

PACKAGES = (("numpy", "numpy"), ("scipy", "scipy"),
            ("flint", "python-flint"), ("psutil", "psutil"),
            ("charset_normalizer", "charset-normalizer"),
            ("_distutils_hack", "setuptools"))


def digest(path):
    result = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def distribution_files(installed):
    """Include unlisted install metadata and every package-owned top-level tree."""
    root = Path(installed.locate_file("")).resolve()
    recorded = {Path(installed.locate_file(relative)).resolve()
                for relative in installed.files or ()}
    if not recorded:
        raise ValueError("The installed distribution has no complete file record")
    trees = set()
    for path in recorded:
        if path.is_relative_to(root):
            top = root / path.relative_to(root).parts[0]
            if top.is_dir():
                trees.add(top)
    complete = recorded | {path.resolve() for tree in trees for path in tree.rglob('*') if path.is_file()}
    return sorted(path for path in complete
        if path.suffix != '.pyc' and '__pycache__' not in path.parts)


def build():
    files, packages, roots = {}, {}, set()
    for module, distribution in PACKAGES:
        installed = metadata.distribution(distribution)
        origin = Path(util.find_spec(module).origin).resolve()
        root = Path(installed.locate_file("")).resolve()
        roots.add(str(root))
        paths = []
        for path in distribution_files(installed):
            if not path.is_file():
                raise FileNotFoundError("A recorded installed dependency is missing: " + str(path))
            files[str(path)] = digest(path)
            paths.append(str(path))
        if str(origin) not in paths:
            raise ValueError("The module origin is absent from its complete distribution manifest")
        packages[module] = {"distribution": distribution, "version": installed.version,
            "module_origin": str(origin), "files": sorted(paths)}
    return {"schema": "complete-installed-mathematical-dependencies-v1",
        "packages": packages, "files": dict(sorted(files.items())),
        "package_roots": sorted(roots), "file_count": len(files),
        "total_file_bytes": sum(Path(path).stat().st_size for path in files),
        "bytecode_policy": "No mathematical-package pyc file is admitted; source is read with -B.",
        "runtime": {"python": sys.version, "executable": str(Path(sys.executable).resolve()),
            "executable_sha256": digest(Path(sys.executable).resolve()),
            "platform": platform.platform(),
            "scope": "Installed package files and bundled native libraries are hashed completely. The kernel, standard library and unbundled operating-system libraries remain stated environment assumptions."},
        "task_selected": False, "score_claim": 0}


def verify(manifest):
    if manifest.get("schema") != "complete-installed-mathematical-dependencies-v1":
        raise ValueError("A complete mathematical-package manifest is required")
    files = manifest["files"]
    expected, roots = set(), set()
    for module, distribution in PACKAGES:
        package = manifest["packages"][module]
        roots.add(str(Path(metadata.distribution(distribution).locate_file("")).resolve()))
        if package["distribution"] != distribution or metadata.version(distribution) != package["version"]:
            raise ValueError("An installed mathematical package version changed: " + module)
        if str(Path(util.find_spec(module).origin).resolve()) != package["module_origin"]:
            raise ValueError("A mathematical import origin changed: " + module)
        current = {str(path) for path in distribution_files(metadata.distribution(distribution))}
        if current != set(package["files"]):
            raise ValueError("The complete installed distribution inventory changed: " + module)
        expected.update(current)
    if expected != set(files) or len(files) != manifest["file_count"]:
        raise ValueError("The mathematical-package file inventory is incomplete")
    if sorted(roots) != manifest["package_roots"]:
        raise ValueError("The declared package roots differ from the actual installed distributions")
    for path, expected_hash in files.items():
        if not Path(path).is_file() or digest(path) != expected_hash:
            raise ValueError("A frozen mathematical dependency changed: " + path)
    if str(Path(sys.executable).resolve()) != manifest["runtime"]["executable"] or sys.version != manifest["runtime"]["python"]:
        raise ValueError("The running Python executable or version differs from the freeze")
    if digest(manifest["runtime"]["executable"]) != manifest["runtime"]["executable_sha256"]:
        raise ValueError("The Python executable changed")
    return {"verified_files": len(files), "verified_packages": len(PACKAGES),
        "scope": manifest["runtime"]["scope"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if bool(args.out) == bool(args.verify):
        parser.error("Choose one of --out and --verify")
    if args.out:
        if args.out.exists():
            raise FileExistsError("An existing dependency manifest cannot be replaced")
        value = build()
        args.out.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
        print(json.dumps({"files": value["file_count"], "bytes": value["total_file_bytes"],
            "manifest_sha256": digest(args.out), "task_selected": False}))
    else:
        print(json.dumps(verify(json.loads(args.verify.read_text()))))
