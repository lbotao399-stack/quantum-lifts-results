"""Authenticate every prospective file and unchanged public dependency."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REFERENCE_COUNTS = {"wigner": 512, "poisson": 32768}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def unique_object(pairs):
    answer = {}
    for key, value in pairs:
        require(key not in answer, "Duplicate JSON key: " + key)
        answer[key] = value
    return answer


def read_json(path):
    return json.loads(Path(path).read_bytes(), object_pairs_hook=unique_object)


def safe_relative(path):
    parsed = PurePosixPath(path)
    require(bool(parsed.parts) and not parsed.is_absolute() and parsed.as_posix() == path
            and ".." not in parsed.parts and "\\" not in path, "Unsafe registered path")
    return path


def authenticate_inputs():
    manifest = read_json(HERE / "INPUTS.json")
    require(manifest["baseline_commit"] == "18039d8a5d8ba91807a5bc9922ebef3dcf60e295",
            "Unexpected scientific baseline")
    hashes = {}
    for record in manifest["files"]:
        path = ROOT / safe_relative(record["path"])
        require(not path.is_symlink() and path.is_file(), "Missing regular public input: " + record["path"])
        raw = path.read_bytes()
        require(len(raw) == record["bytes"] and digest(raw) == record["sha256"],
                "An unchanged public input differs from its pin: " + record["path"])
        hashes[record["path"]] = record["sha256"]
    return manifest, hashes


def check_plan_and_seeds(plan, seeds):
    require(plan["schema"] == "matched-chaos-calibration-v2", "Unexpected plan schema")
    require(plan["independent_trials"] == REFERENCE_COUNTS and plan["matrix_dimension"] == 128,
            "The prospective sample counts cannot be changed")
    require(plan["statistic"]["threshold_rational"] == [23, 50], "The classifier threshold cannot change")
    require(plan["acceptance"]["maximum_false_positive_probability"] == [1, 100]
            and plan["acceptance"]["minimum_power"] == [9, 10]
            and plan["acceptance"]["one_sided_binomial_alpha_each"] == [1, 40],
            "The frozen scientific criteria cannot change")
    require(plan["acceptance"]["maximum_observed_errors"] == {"poisson": 292, "wigner": 37},
            "The prospective integer cutoffs cannot change")
    require(plan["resource_limits"] == {
        "cpu_workers": 1, "cpu_seconds": 1200, "wall_seconds": 1800,
        "maximum_resident_bytes": 1073741824, "artifact_bytes": 268435456,
        "metadata_reservation_bytes": 8388608,
    }, "The registered experiment-v2 budget cannot change")
    previous = read_json(ROOT / "algorithms/chaos_calibration_20261204/SEEDS.json")
    previous_set = set(previous["wigner"] + previous["poisson"])
    complete = []
    for kind, count in REFERENCE_COUNTS.items():
        require(len(seeds[kind]) == count, "Incomplete public seed book: " + kind)
        require(all(isinstance(seed, str) and re.fullmatch(r"[0-9a-f]{64}", seed) for seed in seeds[kind]),
                "Every registered seed must be exactly 256 bits")
        complete.extend(seeds[kind])
    require(not (set(complete) & previous_set), "A new seed overlaps the archived experiment")
    require(seeds["experiment"] == "chaos_calibration_20261209-v2", "Unexpected seed-book domain")
    return {"fresh_seeds": len(complete), "archived_seeds": len(previous_set),
            "overlap": 0, "fresh_duplicates_retained": len(complete) - len(set(complete))}


def authenticate_registration(registration_sha):
    require(__debug__, "Python assertions must remain enabled for the frozen numerical code")
    require(re.fullmatch(r"[0-9a-f]{40}", registration_sha) is not None,
            "Supply the immutable public registration commit")
    plan = read_json(HERE / "PLAN.json")
    require(plan["registration_files"] == sorted(set(plan["registration_files"])),
            "Registration files must be explicit, unique and sorted")
    hashes = {}
    for name in plan["registration_files"]:
        path = HERE / safe_relative(name)
        require(not path.is_symlink() and path.is_file(), "Missing regular registration file: " + name)
        relative = path.relative_to(ROOT).as_posix()
        registered = subprocess.check_output(
            ["git", "--no-replace-objects", "show", registration_sha + ":" + relative], cwd=ROOT)
        actual = path.read_bytes()
        require(registered == actual, "File differs from immutable public registration: " + relative)
        hashes[name] = digest(actual)
    _, input_hashes = authenticate_inputs()
    seeds = read_json(HERE / "SEEDS.json")
    seed_check = check_plan_and_seeds(plan, seeds)
    return plan, seeds, hashes, input_hashes, seed_check


def load_frozen_implementation():
    authenticate_inputs()
    for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[variable] = "1"
    if hasattr(os, "sched_getaffinity"):
        os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    legacy = ROOT / "algorithms/chaos_calibration_20261204"
    for name, filename in (("numeric_certificate", "numeric_certificate.py"),
                           ("frozen_chaos_calibration_v1", "run.py")):
        specification = importlib.util.spec_from_file_location(name, legacy / filename)
        module = importlib.util.module_from_spec(specification)
        sys.modules[name] = module
        specification.loader.exec_module(module)
    return sys.modules["frozen_chaos_calibration_v1"], sys.modules["numeric_certificate"]
