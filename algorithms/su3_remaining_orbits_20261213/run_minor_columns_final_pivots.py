"""Registered literal minor-column certificates of the complete native map."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import tempfile
import time

PACKAGE = Path(__file__).resolve().parent
ROOT = PACKAGE.parents[1]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, value):
    pending = path.with_suffix(path.suffix + ".writing")
    pending.write_text(json.dumps(value, indent=2) + "\n")
    pending.replace(path)


def validate_minor(value, height, full_dimension, selected, prime):
    rank = value["rank"]
    assert 0 <= rank <= min(height, len(selected)) and 0 < value["det"] < prime
    assert len(value["rows"]) == len(set(value["rows"])) == rank
    assert all(0 <= index < height for index in value["rows"])
    assert len(value["columns"]) == len(set(value["columns"])) == rank
    assert value["columns"] == sorted(value["columns"])
    assert all(0 <= index < full_dimension and index in selected for index in value["columns"])
    return rank


def run(repository, output, case_name):
    total_started = time.monotonic_ns()
    registration_path = PACKAGE / "MINOR_COLUMNS_FINAL_PIVOTS_REGISTRATION.json"
    registration = json.loads(registration_path.read_bytes())
    case = registration["cases"][case_name]
    for relative, expected in registration["source_sha256"].items():
        assert digest(ROOT / relative) == expected
    for relative, expected in registration["input_sha256"].items():
        assert digest(ROOT / relative) == expected
    native = repository / "algorithms/dual_singlets_20261118/taylor_hooks"
    for relative, expected in registration["native_source_sha256"].items():
        assert digest(native / relative) == expected
    plan = json.loads((PACKAGE / "minor_column_inputs/selection-plan-final-pivots.json").read_bytes())[case["selection_plan"]]
    selected = plan["selected_full_source_columns"]
    full_dimension = plan["complete_source_dimension"]
    assert selected == sorted(set(selected)) and len(selected) == case["evaluated_columns"]
    assert full_dimension == case["complete_source_dimension"]
    assert all(0 <= value < full_dimension for value in selected)
    assert all(row["selected_count"] > 0 for row in plan["skeleton_selection"])
    output.mkdir(parents=True, exist_ok=True)
    number = len(list(output.glob("attempt-[0-9][0-9][0-9].json"))) + 1
    prefix = output / f"attempt-{number:03d}"
    receipt_path = prefix.with_suffix(".json")
    stdout, stderr = prefix.with_suffix(".stdout.part"), prefix.with_suffix(".stderr.txt")
    columns_path = prefix.with_suffix(".columns.txt")
    columns_path.write_text("\n".join(map(str, selected)) + "\n")
    weight = case["weight"]
    arguments = ["SU3", *weight[2:], *weight[:2], case["length"], case["prime"], case["seed"],
                 "edge", str(columns_path.resolve()), case["minor_goal"]]
    record = dict(schema="native-minor-column-attempt-v1", case=case_name,
                  registration_sha256=digest(registration_path), driver_sha256=digest(Path(__file__)),
                  source_sha256=digest(PACKAGE / "native_minor_columns.cpp"),
                  selection_plan_sha256=digest(PACKAGE / "minor_column_inputs/selection-plan-final-pivots.json"),
                  columns=columns_path.name, columns_sha256=digest(columns_path),
                  native_arguments=arguments, start_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                  status="preparing", stdout=stdout.name, stderr=stderr.name)
    write(receipt_path, record)
    budget = registration["resources"]
    with tempfile.TemporaryDirectory(prefix="su3-native-minor-columns-") as temporary:
        binary = Path(temporary) / "native_minor_columns"
        compile_started = time.monotonic_ns()
        subprocess.run(["c++", "-std=c++17", "-O3", "-I", str(native/"native"), "-I", str(native),
                        str(PACKAGE/"native_minor_columns.cpp"), "-o", str(binary)], check=True)
        record.update(binary_sha256=digest(binary), compilation_elapsed_ns=time.monotonic_ns()-compile_started,
                      status="running")
        write(receipt_path, record)
        def limits():
            resource.setrlimit(resource.RLIMIT_AS, (budget["address_space_bytes"],)*2)
            resource.setrlimit(resource.RLIMIT_CPU, (budget["native_cpu_seconds"], budget["native_cpu_seconds"]+1))
        before = resource.getrusage(resource.RUSAGE_CHILDREN)
        started = time.monotonic_ns()
        expired = False
        with stdout.open("wb") as out, stderr.open("wb") as err:
            child = subprocess.Popen([str(binary), *map(str, arguments)], stdout=out, stderr=err,
                                     env={**os.environ, "PAR_THREADS":"1",
                                          "SU3_NATIVE_CHECKPOINT_PATH":str(prefix.with_suffix(".checkpoint.json"))},
                                     preexec_fn=limits, start_new_session=True)
            try:
                exit_code = child.wait(timeout=budget["native_elapsed_seconds"])
            except subprocess.TimeoutExpired:
                expired = True
                os.killpg(child.pid, signal.SIGTERM)
                try:
                    exit_code = child.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    os.killpg(child.pid, signal.SIGKILL)
                    exit_code = child.wait()
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        record.update(exit_code=exit_code, native_elapsed_ns=time.monotonic_ns()-started,
                      user_cpu_seconds=after.ru_utime-before.ru_utime,
                      system_cpu_seconds=after.ru_stime-before.ru_stime,
                      cumulative_peak_rss_kib=after.ru_maxrss,
                      wrapper_total_elapsed_ns=time.monotonic_ns()-total_started,
                      stdout_sha256=digest(stdout), stderr_sha256=digest(stderr),
                      status="timeout" if expired else "native_failed" if exit_code else "native_completed")
        checkpoint_path = prefix.with_suffix(".checkpoint.json")
        if checkpoint_path.exists():
            checkpoint = json.loads(checkpoint_path.read_bytes())
            assert (checkpoint["length"],checkpoint["prime"],checkpoint["seed"]) == (case["length"],case["prime"],case["seed"])
            assert checkpoint["sector"] == weight[2:]+weight[:2]
            assert checkpoint["cochains"] == full_dimension and checkpoint["evaluated_source_columns"] == len(selected)
            rank = validate_minor(checkpoint["minor"],checkpoint["evaluated_rows"],full_dimension,set(selected),case["prime"])
            record.update(checkpoint=checkpoint_path.name,checkpoint_sha256=digest(checkpoint_path),
                          checkpoint_stage=checkpoint["stage"],checkpoint_rank_lower_bound=rank)
        write(receipt_path, record)
        if expired or exit_code:
            print(json.dumps(record),flush=True)
            return 1
        raw = json.loads(stdout.read_bytes())
        assert raw["mode"] == "streamed_native_minor_columns" and raw["gauge"] == "SU3"
        assert raw["calculation"] == "edge" and raw["sector"] == weight[2:]+weight[:2]
        assert (raw["length"],raw["prime"],raw["seed"]) == (case["length"],case["prime"],case["seed"])
        assert raw["cochains"] == full_dimension and raw["target_cochains"] == case["complete_target_dimension"]
        assert raw["selected_full_source_columns"] == selected and raw["evaluated_source_columns"] == len(selected)
        assert raw["minor_goal"] == case["minor_goal"]
        rank = validate_minor(raw["outgoing"],raw["outgoing_rows"],full_dimension,set(selected),case["prime"])
        same_evidence = None
        if "same_evidence_reference" in case:
            reference_path = ROOT/case["same_evidence_reference"]
            reference = json.loads(reference_path.read_bytes())
            assert raw["outgoing"] == reference["outgoing"]
            for field in ("cochains","target_cochains","target_skeletons","visited_target_skeletons",
                          "outgoing_rows","classical_functional_sweep_complete","minor_goal","prime","seed","length","sector"):
                assert raw[field] == reference[field]
            same_evidence = dict(reference_sha256=digest(reference_path),
                                 all_outgoing_mathematical_fields_equal=True,
                                 selected_column_count=len(selected),full_source_dimension=full_dimension)
        final = prefix.with_suffix(".stdout.json")
        stdout.replace(final)
        record.update(status="validated_literal_minor",stdout=final.name,
                      result=dict(length=case["length"],prime=case["prime"],cochains=full_dimension,
                                  evaluated_columns=len(selected),outgoing_rank_lower_bound=rank,
                                  minor_goal_met=rank>=case["minor_goal"]),same_evidence_control=same_evidence)
        write(receipt_path,record)
        print(json.dumps(record["result"]),flush=True)
        return 0


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--case",required=True)
    args=parser.parse_args()
    raise SystemExit(run(args.repository.resolve(),args.output,args.case))
