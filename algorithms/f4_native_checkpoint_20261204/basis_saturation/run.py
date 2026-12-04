"""Bounded native terminal-bank assembly, exact rank and inverse certificates."""
import argparse
import gzip
from hashlib import sha256
import importlib.util
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys
from time import perf_counter, process_time

HERE = Path(__file__).resolve().parent


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def cpu():
    child = resource.getrusage(resource.RUSAGE_CHILDREN)
    return process_time() + child.ru_utime + child.ru_stime


def save_binary(directory, name, raw, task_root, maximum_bytes):
    compressed = gzip.compress(raw, mtime=0)
    target = directory / name
    existing_bytes = sum(path.stat().st_size for path in task_root.rglob("*") if path.is_file())
    if existing_bytes + len(compressed) > maximum_bytes:
        raise RuntimeError("registered task-data allowance exhausted before binary write")
    temporary = target.with_suffix(".tmp")
    temporary.write_bytes(compressed)
    temporary.replace(target)
    return {"file": name, "file_sha256": sha256(compressed).hexdigest(),
            "raw_sha256": sha256(raw).hexdigest(), "raw_bytes": len(raw)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--build-directory", type=Path, required=True)
    parser.add_argument("--phase", choices=("primary", "validation"), default="primary")
    parser.add_argument("--max-candidates", type=int)
    args = parser.parse_args()
    wall_start = perf_counter()
    registration_bytes = (HERE / "registration.json").read_bytes()
    registration = json.loads(registration_bytes)
    for name, expected in registration["files"].items():
        if sha256((HERE / name).read_bytes()).hexdigest() != expected:
            raise ValueError("registered source/input changed: " + name)
    plan = json.loads((HERE / "plan.json").read_text())
    bank = json.loads((HERE / plan["candidate_file"]).read_text())
    resources = plan["resources"]
    if sha256((HERE / plan["candidate_file"]).read_bytes()).hexdigest() != plan["candidate_sha256"]:
        raise ValueError("candidate bank does not match the prospective plan")
    directory = args.output / args.phase
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / "receipt.json"
    primary = None
    if args.phase == "primary":
        prime = plan["primary_prime"]
        schedule = plan["evaluation_order"]
        total_cap = resources["cumulative_primary_CPU_seconds"]
    else:
        primary = json.loads((args.output / "primary/receipt.json").read_text())
        if primary["status"] not in ("saturated", "finite_bank_exhausted", "registered_resource_cap"):
            raise ValueError("primary finite trial must finish before secondary validation")
        if primary["checkpoint_sha256"] != digest({k: v for k, v in primary.items() if k != "checkpoint_sha256"}):
            raise ValueError("primary receipt checksum differs")
        prime = plan["validation_prime"]
        schedule = primary["certificate"]["candidate_ids"]
        total_cap = resources["cumulative_validation_CPU_seconds"]
    registration_sha = sha256(registration_bytes).hexdigest()
    terminal_states = ("saturated", "finite_bank_exhausted", "registered_resource_cap", "validation_complete")
    if path.exists():
        result = json.loads(path.read_text())
        old_digest = result.pop("checkpoint_sha256", None)
        if old_digest != digest(result) or result["registration_sha256"] != registration_sha:
            raise ValueError("checkpoint checksum or registration differs")
        if result["status"] in terminal_states:
            raise ValueError("finished trial receipt is immutable")
        if result["schedule"] != schedule or result["phase"] != args.phase or result["prime"] != prime:
            raise ValueError("checkpoint schedule or phase differs")
        ids = [i for batch in result["batches"] for i in batch["candidate_ids"]]
        if ids != schedule[:len(ids)] or result["completed_candidates"] != len(ids):
            raise ValueError("checkpoint is not the exact registered candidate prefix")
        for batch in result["batches"]:
            raw_file = (directory / batch["file"]).read_bytes()
            if sha256(raw_file).hexdigest() != batch["file_sha256"]:
                raise ValueError("saved native vector block checksum differs")
            raw = gzip.decompress(raw_file)
            if sha256(raw).hexdigest() != batch["raw_sha256"] or len(raw) != len(batch["candidate_ids"]) * 1040 * 2:
                raise ValueError("saved native vector block shape differs")
        for certificate in result["certificates"]:
            for key in ("minor", "inverse"):
                record = certificate[key]
                saved = (directory / record["file"]).read_bytes()
                if sha256(saved).hexdigest() != record["file_sha256"]:
                    raise ValueError("saved rank certificate checksum differs")
                raw = gzip.decompress(saved)
                if sha256(raw).hexdigest() != record["raw_sha256"] or len(raw) != 2 * certificate["rank"] ** 2:
                    raise ValueError("saved rank certificate shape differs")
        prior_cpu = result["total_cpu_seconds"]
        result["resume_count"] += 1
    else:
        prior_cpu = 0
        result = {"schema": "f4-terminal-native-bank-receipt-v1", "phase": args.phase, "prime": prime,
                  "registration_sha256": registration_sha, "schedule": schedule, "batches": [],
                  "completed_candidates": 0, "rank_checks": [], "certificate": None, "certificates": [], "stages": [],
                  "resume_count": 0, "status": "running", "points_claimed": 0,
                  "complete_C04": False, "complete_terminal_basis": False}
        if primary is not None:
            result["primary_checkpoint_sha256"] = primary["checkpoint_sha256"]
    remaining = total_cap - prior_cpu
    if remaining < 35:
        raise ValueError("insufficient registered CPU allowance to start another stage")
    resource.setrlimit(resource.RLIMIT_AS, (resources["hard_address_space_bytes"],) * 2)
    resource.setrlimit(resource.RLIMIT_CPU, (min(resources["per_process_hard_CPU_seconds"], int(remaining)),) * 2)
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    stage_limit = min(resources["per_stage_soft_CPU_seconds"], remaining - 30)
    stage = {"first_candidate": result["completed_candidates"]}
    result["stages"].append(stage)

    def checkpoint(status=None):
        if status is not None:
            result["status"] = status
        measured_cpu = cpu()
        stage.update({"completed_candidates": result["completed_candidates"], "cpu_seconds": measured_cpu,
                      "wall_seconds": perf_counter() - wall_start, "status": result["status"]})
        result["total_cpu_seconds"] = prior_cpu + measured_cpu
        result["peak_resident_memory_bytes"] = max(result.get("peak_resident_memory_bytes", 0),
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
            resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * 1024)
        result["task_data_bytes_before_receipt_write"] = sum(item.stat().st_size
            for item in args.output.rglob("*") if item.is_file())
        result.pop("checkpoint_sha256", None)
        result["checkpoint_sha256"] = digest(result)
        temporary = path.with_suffix(".tmp")
        serialized = json.dumps(result, sort_keys=True, indent=2) + "\n"
        if result["task_data_bytes_before_receipt_write"] + len(serialized.encode()) > resources["maximum_task_bytes"]:
            raise RuntimeError("registered task-data allowance exhausted before receipt write")
        temporary.write_text(serialized)
        temporary.replace(path)

    def stop(signum, frame):
        raise TimeoutError("registered stage CPU safeguard")

    signal.signal(signal.SIGPROF, stop)
    signal.setitimer(signal.ITIMER_PROF, max(1, min(585, remaining - 15)))
    checkpoint("running")
    contexts = []
    pending_vectors, pending_scalars, pending_ids, pending_gram_checks = [], [], [], []
    try:
        import numpy as np
        import flint
        from flint import nmod_mat
        sys.path.insert(0, str(HERE.parent / "middle_native"))
        from native import NativeOpening
        from arithmetic import gram_product, gram_dual_coordinate, check_terminal
        spec = importlib.util.spec_from_file_location("f4_native_kernel_audit", HERE.parent / "middle_native/verify.py")
        audit = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(audit)
        result["software"] = {"python": sys.version.split()[0], "numpy": np.__version__, "python_flint": flint.__version__}
        source = HERE.parent / "middle_native/opened.cpp"
        source_sha = sha256(source.read_bytes()).hexdigest()
        binary = args.build_directory / ("f4-opened-" + source_sha + ".so")
        args.build_directory.mkdir(parents=True, exist_ok=True)
        command = ["c++", "-std=c++17", "-O3", "-fPIC", "-shared", str(source), "-o", str(binary)]
        if not binary.is_file():
            subprocess.run(command, check=True, capture_output=True, text=True, timeout=60)
        build = {"source_sha256": source_sha, "binary_sha256": sha256(binary.read_bytes()).hexdigest(),
                 "compiler": subprocess.check_output(["c++", "--version"], text=True).splitlines()[0], "flags": command[1:5]}
        if result.get("build", build) != build:
            raise ValueError("resumed compiler/binary differs")
        result["build"] = build
        values = np.zeros((len(schedule), 1040), dtype=np.uint16)
        start = 0
        for batch in result["batches"]:
            block = np.frombuffer(gzip.decompress((directory / batch["file"]).read_bytes()), dtype="<u2").reshape(-1, 1040)
            values[start:start + len(block)] = block
            start += len(block)
        sparse = json.loads(gzip.decompress((HERE / "../../f4_resume_20261204/native26.json.gz").read_bytes()))["matrices"]
        native_relations = []
        for seed in plan["point_seeds"]:
            native = NativeOpening(binary, seed, prime, resources["native_cache_entries_per_point"])
            contexts.append(native)
            _, gauge, count = audit.native_directions(native.coefficients.tolist(), sparse, prime)
            native_relations.append(np.asarray(gauge, dtype=np.int64))
        result["full_commutator_matrix_entries_reconstructed_per_stage"] = len(contexts) * count

        def flush():
            if not pending_ids:
                return
            first = result["completed_candidates"]
            last = first + len(pending_ids)
            block = np.asarray(pending_vectors, dtype="<u2")
            record = save_binary(directory, f"block-{first:05d}-{last:05d}.u16.gz", block.tobytes(), args.output, resources["maximum_task_bytes"])
            record.update({"first_position": first, "last_position": last, "candidate_ids": pending_ids.copy(),
                           "scalar_values": pending_scalars.copy(), "gram_dual_controls": pending_gram_checks.copy(),
                           "nonzero_coordinates": [int(np.count_nonzero(row)) for row in block],
                           "Euler_checks": 5 * len(pending_ids), "flavour_checks": 65 * len(pending_ids),
                           "gauge_checks": 260 * len(pending_ids)})
            values[first:last] = block
            result["batches"].append(record)
            result["completed_candidates"] = last
            pending_vectors.clear(); pending_scalars.clear(); pending_ids.clear(); pending_gram_checks.clear()
            checkpoint()

        def rank_check(certificate=False):
            count = result["completed_candidates"]
            full = np.ascontiguousarray(values[:count].T)
            matrix = nmod_mat(1040, count, memoryview(full.ravel()), prime)
            reduced, rank = matrix.rref()
            rank = int(rank)
            if rank > plan["required_terminal_dimension"]:
                raise ArithmeticError("observed rank exceeds the unchanged complete character dimension")
            pivots = []
            previous = -1
            for i in range(rank):
                previous = next(j for j in range(previous + 1, count) if reduced[i, j])
                pivots.append(previous)
            if not result["rank_checks"] or result["rank_checks"][-1]["candidate_count"] != count:
                result["rank_checks"].append({"candidate_count": count, "rank": rank,
                                              "candidate_positions": pivots, "cpu_seconds_at_check": prior_cpu + cpu()})
            if certificate:
                chosen = np.ascontiguousarray(values[pivots])
                native_matrix = nmod_mat(rank, 1040, memoryview(chosen.ravel()), prime)
                function_reduced, other_rank = native_matrix.rref()
                if int(other_rank) != rank:
                    raise ArithmeticError("selected native rows lost rank")
                functional_positions = []
                previous = -1
                for i in range(rank):
                    previous = next(j for j in range(previous + 1, 1040) if function_reduced[i, j])
                    functional_positions.append(previous)
                minor = np.ascontiguousarray(chosen[:, functional_positions])
                square = nmod_mat(rank, rank, memoryview(minor.ravel()), prime)
                determinant = int(square.det())
                if not determinant:
                    raise ArithmeticError("selected native minor vanishes")
                inverse = square.inv()
                inverse_array = np.asarray([[int(inverse[i, j]) for j in range(rank)] for i in range(rank)], dtype="<u2")
                lower = {"candidate_count": count, "rank": rank, "candidate_positions": pivots,
                         "candidate_ids": [schedule[i] for i in pivots], "functional_positions": functional_positions,
                         "determinant": determinant, "prime": prime,
                         "minor": save_binary(directory, f"minor-{count:05d}.u16.gz", minor.astype("<u2").tobytes(), args.output, resources["maximum_task_bytes"]),
                         "inverse": save_binary(directory, f"inverse-{count:05d}.u16.gz", inverse_array.tobytes(), args.output, resources["maximum_task_bytes"])}
                result["certificate"] = lower
                if not result["certificates"] or result["certificates"][-1]["candidate_count"] != count:
                    result["certificates"].append(lower)
                elif result["certificates"][-1] != lower:
                    raise ArithmeticError("recomputed checkpoint certificate differs")
                result["complete_terminal_basis"] = rank == plan["required_terminal_dimension"]
            checkpoint()
            return rank

        first_count = result["completed_candidates"]
        stop_reason = None
        for position in range(first_count, len(schedule)):
            candidate_id = schedule[position]
            candidate = bank["candidates"][candidate_id]
            if candidate["id"] != candidate_id:
                raise ValueError("candidate ID mismatch")
            result["attempted_candidate"] = candidate_id
            vector, scalars, gram_checks = [], [], []
            for point, native in enumerate(contexts):
                if candidate["kind"] == "trace":
                    gradient, scalar = native.terminal(candidate["traces"]), native.scalar(candidate["traces"])
                elif candidate["kind"] == "gram_determinant_product":
                    gradient, scalar = gram_product(native)
                    for coordinate in (0, 51, 52, 103, 104, 155, 156, 207):
                        reference = gram_dual_coordinate(native, coordinate)
                        if reference != int(gradient.reshape(208)[coordinate]):
                            raise ArithmeticError("independent Gram determinant derivative differs")
                        gram_checks.append([point, coordinate, reference])
                else:
                    raise ValueError("unsupported literal invariant kind")
                check_terminal(gradient, scalar, native.coefficients, prime, native_relations[point])
                vector.extend(int(value) for value in gradient.reshape(208))
                scalars.append(int(scalar))
            pending_vectors.append(vector); pending_scalars.append(scalars); pending_ids.append(candidate_id)
            pending_gram_checks.extend(gram_checks)
            done = result["completed_candidates"] + len(pending_ids)
            if len(pending_ids) == 32:
                flush()
                last_rank_count = result["rank_checks"][-1]["candidate_count"] if result["rank_checks"] else 0
                if result["completed_candidates"] >= last_rank_count + 128:
                    rank = rank_check()
                    if args.phase == "primary" and rank == plan["required_terminal_dimension"]:
                        stop_reason = "saturated"
                        break
            if args.max_candidates is not None and done - first_count >= args.max_candidates:
                stop_reason = "deliberately_interrupted"
                break
            if cpu() >= stage_limit:
                stop_reason = "registered_resource_cap" if remaining < resources["per_stage_soft_CPU_seconds"] + 30 else "checkpointed"
                break
        else:
            stop_reason = "finite_bank_exhausted" if args.phase == "primary" else "validation_complete"
        flush()
        rank = rank_check(certificate=True)
        if args.phase == "primary" and rank == plan["required_terminal_dimension"]:
            stop_reason = "saturated"
        if args.phase == "validation":
            result["primary_rank"] = primary["certificate"]["rank"]
            result["secondary_prime_preserves_primary_rank"] = rank == primary["certificate"]["rank"]
        result["scientific_sha256"] = digest({key: result[key] for key in
            ("phase", "prime", "registration_sha256", "completed_candidates", "batches", "certificate", "certificates", "complete_terminal_basis")})
        checkpoint(stop_reason)
    except TimeoutError as error:
        result["error"] = str(error)
        checkpoint("stopped_by_stage_safeguard")
    except BaseException as error:
        result["error"] = repr(error)
        checkpoint("failed_preserved_for_review")
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        for native in contexts:
            native.close()
        checkpoint()
    print(json.dumps({key: result.get(key) for key in ("phase", "status", "completed_candidates", "complete_terminal_basis",
        "total_cpu_seconds", "peak_resident_memory_bytes", "resume_count", "scientific_sha256")}
        | {"rank": result["certificate"]["rank"] if result["certificate"] else None}), flush=True)


if __name__ == "__main__":
    main()
