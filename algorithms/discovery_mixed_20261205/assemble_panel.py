#!/usr/bin/env python3
"""Package retained registered attempts and independently accepted exact results.

The assembler never runs a solver and never promotes an unreviewed constructor
or a partial attempt to an accepted scientific result.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def dump(path, value):
    Path(path).write_text(json.dumps(value, sort_keys=True, indent=2) + "\n")


def copy_retained(source, destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        if source.read_bytes() != destination.read_bytes():
            raise ValueError("Retained packet bytes would be overwritten: " + str(destination))
    else:
        shutil.copyfile(source, destination)


def retained_files(directory):
    for path in sorted(directory.rglob("*")):
        if not path.is_file():
            continue
        if any(part in ("__pycache__", ".git") for part in path.parts):
            continue
        if path.suffix in (".json", ".log", ".txt") or path.name.endswith(".json.gz"):
            yield path


def authenticate_attempt(directory, receipt, task):
    if receipt["task"] != task:
        raise ValueError("Attempt task differs from prospective registration")
    if not receipt.get("passed"):
        return None, None, "unknown_retained_attempt"
    if receipt.get("exit_code") != 0 or receipt.get("timed_out"):
        raise ValueError("A failed or timed-out attempt was labelled successful")
    if not receipt.get("source_files_unchanged"):
        raise ValueError("Successful run changed its producer source")
    constructor_path = directory / "receipt.json"
    if sha(constructor_path) != receipt["constructor_receipt_sha256"]:
        raise ValueError("Constructor receipt hash differs from runner")
    constructor = read(constructor_path)
    certificate = read(directory / "finite_certificate.json")
    if not constructor.get("passed") or not certificate.get("passed"):
        raise ValueError("Incomplete constructor cannot be accepted")
    for item in (constructor, certificate):
        if (item["rank"], item["weight"], item["source_length"]) != (
                task["rank"], task["weight"], task["length"]):
            raise ValueError("Certificate native task mismatch")
    for filename, digest in constructor["output_sha256"].items():
        if Path(filename).is_absolute() or ".." in Path(filename).parts:
            raise ValueError("Unsafe output path")
        if sha(directory / filename) != digest:
            raise ValueError("Output hash mismatch: " + filename)
    for row in constructor["source_only_inputs"]:
        if receipt["source_sha256"].get(row["path"]) != row["sha256"]:
            raise ValueError("Constructor consumed an unpinned source")
    review_path = directory / "independent_review.json"
    if not review_path.exists():
        return certificate, None, "constructor_complete_review_pending"
    review = read(review_path)
    if not review.get("passed"):
        return certificate, review, "independent_review_failed"
    if review.get("schema") != "independent-mixed-quotient-review-v1":
        raise ValueError("Unexpected independent receipt schema")
    if (review["rank"], review["weight"], review["source_length"],
            review["fortuitous_quotient_dimension"]) != (task["rank"], task["weight"],
            task["length"], certificate["fortuitous_quotient_dimension"]):
        raise ValueError("Independent review task or quotient does not match")
    for filename, digest in review["packet_sha256"].items():
        if Path(filename).is_absolute() or ".." in Path(filename).parts:
            raise ValueError("Unsafe independent packet path")
        if sha(directory / filename) != digest:
            raise ValueError("Independent review refers to changed packet bytes")
    for filename in (*constructor["output_sha256"], "receipt.json"):
        if review["packet_sha256"].get(filename) != sha(directory / filename):
            raise ValueError("Independent review did not authenticate every constructor output")
    return certificate, review, "independently_accepted"


def assemble(workroots, *, require_complete=False, registration_paths=None):
    registration_paths = [HERE / "REGISTER.json"] if registration_paths is None else registration_paths
    registrations = [read(path) for path in registration_paths]
    tasks = {}
    for registration in registrations:
        for task in registration["prospective_validation_tasks"]:
            if task["name"] in tasks:
                raise ValueError("Duplicate task across registrations: " + task["name"])
            tasks[task["name"]] = task
    observations = {name: [] for name in tasks}
    previous_panel = read(HERE / "PANEL.json") if (HERE / "PANEL.json").exists() else {}
    promotions = list(previous_panel.get("promoted_pending_packets", []))
    attempt_count = 0
    for root in workroots:
        for run_path in sorted(root.glob("*-run.json")):
            receipt = read(run_path)
            name = receipt["task"]["name"]
            if name not in tasks:
                raise ValueError("Unregistered attempted task: " + name)
            directory = root / name
            certificate, review, status = authenticate_attempt(directory, receipt, tasks[name])
            digest = sha(run_path)
            relative = Path("certificates" if status == "independently_accepted" else "retained_attempts") / name / ("attempt-" + digest[:16])
            destination = HERE / relative
            if directory.exists():
                for path in retained_files(directory):
                    copy_retained(path, destination / path.relative_to(directory))
            for suffix, target in (("-start.json", "constructor_start.json"),
                                   ("-run.json", "constructor_run.json"),
                                   (".log", "constructor.log")):
                path = root / (name + suffix)
                if path.exists():
                    copy_retained(path, destination / target)
            # A review-pending packet may have appeared in an earlier immutable
            # checkpoint. Promote its identical bytes; keep all actual failure
            # and interruption records in the accepted packet.
            if status == "independently_accepted":
                old_relative = Path("retained_attempts") / name / ("attempt-" + digest[:16])
                old_directory = HERE / old_relative
                if old_directory.exists():
                    for old_path in old_directory.rglob("*"):
                        if old_path.is_file():
                            new_path = destination / old_path.relative_to(old_directory)
                            if not new_path.exists() or sha(old_path) != sha(new_path):
                                raise ValueError("Promoting a packet would discard distinct retained bytes")
                    shutil.rmtree(old_directory)
                    promotion = {"old_packet": str(old_relative), "accepted_packet": str(relative),
                                 "run_receipt_sha256": digest,
                                 "reason": "Identical constructor packet received independent acceptance; original checkpoint remains immutable history."}
                    if promotion not in promotions:
                        promotions.append(promotion)
            record = {"status": status, "packet": str(relative),
                      "run_receipt_sha256": digest,
                      "execution_variant": receipt.get("execution_variant"),
                      "wall_ns": receipt.get("wall_ns"),
                      "child_cpu_seconds": receipt.get("child_cpu_seconds"),
                      "exit_code": receipt.get("exit_code"),
                      "timed_out": receipt.get("timed_out"),
                      "source_files_unchanged": receipt.get("source_files_unchanged")}
            if certificate is not None:
                record["fortuitous_quotient_dimension"] = certificate["fortuitous_quotient_dimension"]
                record["certificate_mode"] = certificate.get("mode", "full-rational" if "stable_image_rank_over_Q" in certificate else "character-zero")
                for key in ("stable_image_rank_over_Q", "finite_image_rank_over_Q",
                            "finite_image_rank_lower_bound", "identity_image_rank_over_Q",
                            "identity_image_rank_lower_bound", "formal_source_dimension",
                            "formal_outgoing_dimension", "finite_source_dimension",
                            "finite_outgoing_dimension", "complete_identity_dimension",
                            "source_degrees", "outgoing_degrees"):
                    if key in certificate:
                        record[key] = certificate[key]
            if review is not None:
                record["independent_review_sha256"] = sha(directory / "independent_review.json")
                record["independent_passed"] = review.get("passed", False)
                record["independent_exact_ranks"] = {key: review[key] for key in
                    ("stable_image_rank_over_Q", "finite_image_rank_over_Q",
                     "identity_image_rank_over_Q") if key in review}
                for key in ("complete_native_frame_coordinates", "complete_bounded_CRT_zero_coordinates",
                            "complete_literal_derivatives", "independent_literal_Q0_rows", "exterior_degree_couplings"):
                    if key in review:
                        record[key] = review[key]
            observations[name].append(record)
            attempt_count += 1
    task_results = []
    for name, task in tasks.items():
        attempts = observations[name]
        accepted = [row for row in attempts if row["status"] == "independently_accepted"]
        quotients = {row["fortuitous_quotient_dimension"] for row in accepted}
        if len(quotients) > 1:
            raise ValueError("Independent accepted attempts disagree: " + name)
        task_results.append({"task": task,
                             "status": "independently_accepted" if accepted else "incomplete",
                             "fortuitous_quotient_dimension": next(iter(quotients)) if quotients else None,
                             "attempts": attempts})
    complete = all(row["status"] == "independently_accepted" for row in task_results)
    if require_complete and not complete:
        raise ValueError("Registered task panel is not completely independently accepted")
    columns = []
    column_specs = []
    for registration in registrations:
        if "complete_column_window" in registration:
            window = registration["complete_column_window"]
            column_specs.extend((window["rank"], weight, window["lengths"]) for weight in window["weights"])
        elif "complete_length_window" in registration:
            column_specs.append((registration["prospective_validation_tasks"][0]["rank"],
                                 registration["weight"], registration["complete_length_window"]))
    for rank, weight, lengths in column_specs:
        rows = [row for row in task_results if row["task"]["rank"] == rank
                and row["task"]["weight"] == weight and row["task"]["length"] in lengths]
        column_complete = len(rows) == len(lengths) and all(row["status"] == "independently_accepted" for row in rows)
        columns.append({"rank": rank, "weight": weight, "lengths": lengths,
                        "complete": column_complete,
                        "fortuitous_dimensions": [row["fortuitous_quotient_dimension"]
                                                   for row in sorted(rows, key=lambda row: row["task"]["length"])]})
    accepted_native_attempts = [attempt for row in task_results for attempt in row["attempts"]
                               if attempt["status"] == "independently_accepted"
                               and "independent_literal_Q0_rows" in attempt]
    verification_totals = {"complete_native_map_replays": len(accepted_native_attempts),
        "complete_native_frame_coordinates": sum(row.get("complete_native_frame_coordinates", 0)
                                                 for row in accepted_native_attempts),
        "independent_literal_Q0_rows": sum(row["independent_literal_Q0_rows"]
                                          for row in accepted_native_attempts),
        "complete_bounded_CRT_zero_coordinates": sum(row.get("complete_bounded_CRT_zero_coordinates", 0)
                                                     for row in accepted_native_attempts)}
    supplementary_checks = []
    for filename in ("REVIEW_CONTROLS.json", "MODULAR_ZERO_REVIEW.json",
                     "COUPLING_INDEPENDENT_CHECK.json", "MIXED_OVERLAP.json",
                     "DIFFERENTIAL_RAISING_INITIAL.json", "DIFFERENTIAL_RAISING_STRESS.json",
                     "DIFFERENTIAL_RAISING_FINAL.json"):
        path = HERE / filename
        if path.exists():
            check = read(path)
            if not check.get("passed"):
                raise ValueError("Supplementary decisive check did not pass: " + filename)
            supplementary_checks.append({"path": filename, "sha256": sha(path), "passed": True})
    verification_totals["complete_differential_raising_equations"] = sum(
        read(HERE / row["path"]).get("total_raising_equations", 0)
        for row in supplementary_checks)
    panel = {"schema": "complete-mixed-discovery-panel-v1",
             "status": "complete_independently_accepted" if complete else "partial_retained_work",
             "registered_tasks": len(tasks), "retained_attempts": attempt_count,
             "attempt_count_scope": "Constructor runner receipts only; initial failed/interrupted independent review logs and receipts remain inside their retained packets.",
             "independent_verification_totals": verification_totals,
             "supplementary_decisive_checks": supplementary_checks,
             "independently_accepted_tasks": sum(row["status"] == "independently_accepted" for row in task_results),
             "registration_sha256": sha(HERE / "REGISTER.json"),
             "registrations": [{"path": str(path.relative_to(HERE)), "sha256": sha(path)}
                               for path in registration_paths],
             "registration_commit": "e3624bf25419cba5b96a8ada305ac5ca98da3c99",
             "complete_columns": columns, "tasks": task_results,
             "promoted_pending_packets": promotions,
             "source_snapshots": [{"path": str(path.relative_to(HERE)), "sha256": sha(path),
                                    "bytes": path.stat().st_size}
                                   for path in sorted((HERE / "source_snapshots").glob("*")) if path.is_file()],
             "score_claim": 0, "novel_primitive_claim": False, "quantum_lift_claim": None,
             "performance_scope": "Observed separate run receipts only; no campaign median, enclosing panel timer or speedup gate is asserted."}
    dump(HERE / "PANEL.json", panel)
    return panel


def manifest():
    files = {}
    for path in sorted(HERE.rglob("*")):
        if not path.is_file() or path == HERE / "MANIFEST.json":
            continue
        if any(part in ("__pycache__", ".git") for part in path.parts):
            continue
        files[str(path.relative_to(HERE))] = {"sha256": sha(path), "bytes": path.stat().st_size}
    value = {"schema": "complete-mixed-discovery-artifact-manifest-v1", "files": files,
             "file_count_excluding_manifest": len(files),
             "bytes_excluding_manifest": sum(item["bytes"] for item in files.values())}
    dump(HERE / "MANIFEST.json", value)
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workroots", nargs="+", type=Path, required=True)
    parser.add_argument("--require-complete", action="store_true")
    parser.add_argument("--registrations", nargs="+", type=Path, default=[HERE / "REGISTER.json"])
    args = parser.parse_args()
    panel = assemble([path.resolve() for path in args.workroots], require_complete=args.require_complete,
                     registration_paths=[path.resolve() for path in args.registrations])
    result = manifest()
    print(json.dumps({"status": panel["status"],
                      "accepted_tasks": panel["independently_accepted_tasks"],
                      "attempts": panel["retained_attempts"],
                      "files": result["file_count_excluding_manifest"],
                      "bytes": result["bytes_excluding_manifest"]}))


if __name__ == "__main__":
    main()
