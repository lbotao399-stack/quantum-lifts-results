#!/usr/bin/env python3
"""Freeze explicit source-only inputs and generic dependencies before a trial.

This preparer never imports the scientific engine and never enumerates any
charge sector.  Its input file list must be independently reviewed.  It does
not launch a trial, infer target answers, or turn a draft into registration.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import sysconfig

HERE = Path(__file__).resolve().parent


def digest(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as stream:
        while block := stream.read(1024 * 1024):
            value.update(block)
    return value.hexdigest()


def save(path, value):
    Path(path).write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def dependencies(package_names):
    """Pin stdlib, selected complete packages, bundled DSOs, and ldd closure."""
    stdlib = Path(sysconfig.get_path("stdlib")).resolve()
    package_root = Path(sysconfig.get_path("purelib")).resolve()
    roots = [(stdlib, str(stdlib))]
    package_records = []
    for name in package_names:
        assert re.fullmatch(r"[A-Za-z0-9_]+", name)
        module = importlib.import_module(name)
        root = Path(module.__file__).resolve().parent
        destination = "/deps/flint" if name == "flint" else str(root)
        roots.append((root, destination))
        bundled_name = "python_flint.libs" if name == "flint" else name + ".libs"
        bundled = root.parent / bundled_name
        if bundled.is_dir():
            roots.append((bundled, "/deps/" + bundled_name if name == "flint" else str(bundled)))
        package_records.append({"name": name, "version": getattr(module, "__version__", None),
                                "source_root": str(root), "runtime_root": destination})
    mapped = {}
    for root, destination in roots:
        for path in sorted(root.rglob("*")):
            if not path.is_file() or "__pycache__" in path.parts:
                continue
            if root == stdlib and path.is_relative_to(package_root):
                continue
            runtime = str(Path(destination) / path.relative_to(root))
            mapped[runtime] = path.resolve()
    interpreter = Path(sys.executable).resolve()
    mapped[str(interpreter)] = interpreter
    for line in Path("/proc/self/maps").read_text().splitlines():
        fields = line.split(maxsplit=5)
        if len(fields) == 6 and fields[5].startswith("/"):
            path = Path(fields[5]).resolve()
            assert path.is_file()
            # Current mappings are ordinary generic interpreter/dependency
            # files, including locale data.  Relocate bundled flint DSOs.
            runtime = str(path)
            for source_root, destination in roots:
                if destination != str(source_root) and path.is_relative_to(source_root):
                    runtime = str(Path(destination) / path.relative_to(source_root))
            mapped[runtime] = path
    # No target-dependent executable is compiled or invoked here.  ldd is
    # applied only to installed generic interpreter/package shared libraries.
    pending = {path for path in mapped.values()
               if path == interpreter or ".so" in path.name}
    visited = set()
    link_environment = dict(os.environ)
    link_environment["LD_LIBRARY_PATH"] = ":".join(str(root) for root, _ in roots if root.name.endswith(".libs"))
    while pending:
        path = pending.pop()
        if path in visited:
            continue
        visited.add(path)
        completed = subprocess.run(["ldd", str(path)], stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True, check=False, env=link_environment)
        if completed.returncode:
            assert "not a dynamic executable" in completed.stdout or "statically linked" in completed.stdout, (path, completed.stdout)
            continue
        assert "not found" not in completed.stdout, (path, completed.stdout)
        for value in re.findall(r"(?:=>\s*)?(/[^\s()]+)", completed.stdout):
            library = Path(value).resolve()
            assert library.is_file(), value
            # Libraries bundled next to flint keep their /deps relocation.
            relocated = None
            for source_root, destination in roots:
                if library.is_relative_to(source_root):
                    candidate = str(Path(destination) / library.relative_to(source_root))
                    if destination != str(source_root):
                        relocated = candidate
                        break
            mapped[relocated or str(library)] = library
            if library not in visited:
                pending.add(library)
    return {"schema": "pro-runtime-dependencies-v1", "python": sys.version,
            "interpreter": str(interpreter), "packages": package_records,
            "pycache_policy": "Python -S -B -X pycache_prefix=/work/pycache; no installed .pth or cached bytecode execution",
            "files": [{"path": runtime, "bytes": source.stat().st_size,
                       "sha256": digest(source)} for runtime, source in sorted(mapped.items())]}


def prepare(spec_path, destination, launcher):
    spec = json.loads(Path(spec_path).read_text())
    assert spec["schema"] == "pro-input-preparation-spec-v1"
    assert spec["input_review_complete"] is True
    destination = Path(destination).resolve()
    destination.mkdir(parents=True, exist_ok=False)
    kinds = {}
    for row in spec["files"]:
        source = Path(row["source"]).resolve()
        relative = Path(row["destination"])
        assert not relative.is_absolute() and ".." not in relative.parts
        assert not any(value in str(relative).lower() for value in ("highly_innovative", "/private/", "controls/"))
        assert row["input_kind"] in {"generic_source", "generic_dependency", "generic_convention", "reviewed_family_coverage"}
        assert source.is_file() and digest(source) == row["sha256"]
        target = destination / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        assert not target.exists()
        shutil.copyfile(source, target)
        kinds[str(relative)] = row["input_kind"]
    for filename, key in (("runtime-config.json", "runtime_config"), ("task.json", "task")):
        assert not (destination / filename).exists()
        save(destination / filename, spec[key])
        kinds[filename] = "task_charges_only" if key == "task" else "registration_metadata"
    dependency = dependencies(spec["dependency_packages"])
    save(destination / "dependency-manifest.json", dependency)
    kinds["dependency-manifest.json"] = "registration_metadata"
    mounts = spec["readonly_dependency_mounts"]
    assert mounts and all(len(row) == 2 and all(value.startswith("/") for value in row) for row in mounts)
    (destination / "sandbox-mounts.tsv").write_text("".join(a + "\t" + b + "\n" for a, b in mounts))
    kinds["sandbox-mounts.tsv"] = "registration_metadata"
    manifest = {
        "schema": "source-only-pro-input-v1", "synthetic_control": spec["synthetic_control"],
        "contains_target_outputs": False, "status": spec["status"],
        "prospective_registration_commit": spec.get("prospective_registration_commit"),
        "all_other_agents_tool_work_paused": spec.get("all_other_agents_tool_work_paused", False),
        "prior_attempt_history_retained": spec["prior_attempt_history_retained"],
        "preparation_spec_sha256": digest(spec_path),
        "files": [{"path": name, "bytes": (destination / name).stat().st_size,
                   "sha256": digest(destination / name), "input_kind": kind}
                  for name, kind in sorted(kinds.items())],
    }
    assert sum(row["bytes"] for row in manifest["files"]) < 512 * 1024 * 1024
    save(destination / "input-manifest.json", manifest)
    launcher = Path(launcher).resolve()
    assert not launcher.exists()
    command = ["cc", "-O2", "-std=c11", "-Wall", "-Wextra", "-Werror",
               str(HERE / "pro_resource_launcher.c"), "-o", str(launcher), "-lrt"]
    subprocess.run(command, check=True)
    receipt = {
        "schema": "generic-pro-preparation-v1", "target_calculations": 0,
        "does_not_launch_trial": True, "input_root": str(destination),
        "input_manifest_sha256": digest(destination / "input-manifest.json"),
        "launcher": str(launcher), "launcher_sha256": digest(launcher),
        "launcher_source_sha256": digest(HERE / "pro_resource_launcher.c"),
        "prepare_source_sha256": digest(Path(__file__)), "compile_command": command,
        "dependency_manifest_sha256": digest(destination / "dependency-manifest.json"),
        "dependency_files": len(dependency["files"]),
        "dependency_bytes": sum(row["bytes"] for row in dependency["files"]),
    }
    save(launcher.with_suffix(".build.json"), receipt)
    return receipt


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--spec", type=Path, required=True)
    parser.add_argument("--destination", type=Path, required=True)
    parser.add_argument("--launcher", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(prepare(args.spec, args.destination, args.launcher), sort_keys=True))


if __name__ == "__main__":
    main()
