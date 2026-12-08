"""Bounded full-coordinate controls for the native C++ trace opening."""
import argparse
from hashlib import sha256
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--build-directory", type=Path, required=True)
    parser.add_argument("--max-cases", type=int)
    args = parser.parse_args()
    started_wall = perf_counter()
    registration_bytes = (HERE / "registration.json").read_bytes()
    registration = json.loads(registration_bytes)
    for name, expected in registration["files"].items():
        if sha256((HERE / name).read_bytes()).hexdigest() != expected:
            raise ValueError("registered input/source changed: " + name)
    registration_sha = sha256(registration_bytes).hexdigest()
    plan = json.loads((HERE / "plan.json").read_text())
    schedule = plan["cases"]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.output.exists():
        result = json.loads(args.output.read_text())
        checkpoint_sha = result.pop("checkpoint_sha256", None)
        if checkpoint_sha != digest(result) or result["registration_sha256"] != registration_sha:
            raise ValueError("checkpoint checksum or registration differs")
        if result["status"] == "complete":
            raise ValueError("completed receipt is immutable")
        if [row["specification"] for row in result["cases"]] != schedule[:len(result["cases"])]:
            raise ValueError("checkpoint does not match the registered case prefix")
        for row in result["cases"]:
            if row["vector_sha256"] != digest(row["coordinates"]):
                raise ValueError("saved native vector checksum differs")
        prior_cpu = result["total_cpu_seconds"]
        result["resume_count"] += 1
    else:
        prior_cpu = 0
        result = {"schema": "f4-compiled-native-opening-controls-v1", "status": "running",
                  "registration_sha256": registration_sha, "cases": [], "stages": [],
                  "resume_count": 0, "complete_C04": False, "points_claimed": 0}
    remaining = plan["total_cpu_cap_seconds"] - prior_cpu
    if remaining <= 15:
        raise ValueError("no remaining registered CPU allowance")
    resource.setrlimit(resource.RLIMIT_AS, (plan["address_space_cap_bytes"],) * 2)
    resource.setrlimit(resource.RLIMIT_CPU, (int(process_time() + remaining + 1),) * 2)
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    stage = {"first_case": len(result["cases"])}
    result["stages"].append(stage)

    def checkpoint():
        result["total_cpu_seconds"] = prior_cpu + cpu()
        result["peak_resident_memory_bytes"] = max(result.get("peak_resident_memory_bytes", 0),
            resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
            resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * 1024)
        stage.update({"completed_cases": len(result["cases"]), "cpu_seconds_including_build": cpu(),
                      "wall_seconds": perf_counter() - started_wall, "status": result["status"]})
        result.pop("checkpoint_sha256", None)
        result["checkpoint_sha256"] = digest(result)
        temporary = args.output.with_suffix(".tmp")
        temporary.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
        temporary.replace(args.output)

    def stop(signum, frame):
        raise TimeoutError("registered CPU allowance exhausted")

    signal.signal(signal.SIGPROF, stop)
    signal.setitimer(signal.ITIMER_PROF, max(1, remaining - 12))
    result["status"] = "running"
    checkpoint()
    try:
        args.build_directory.mkdir(parents=True, exist_ok=True)
        source_sha = sha256((HERE / "opened.cpp").read_bytes()).hexdigest()
        binary = args.build_directory / ("f4-opened-" + source_sha + ".so")
        command = ["c++", "-std=c++17", "-O3", "-fPIC", "-shared", str(HERE / "opened.cpp"), "-o", str(binary)]
        if not binary.exists():
            subprocess.run(command, check=True, timeout=60, capture_output=True, text=True)
        build = {"source_sha256": source_sha, "binary_sha256": sha256(binary.read_bytes()).hexdigest(),
                 "compiler": subprocess.check_output(["c++", "--version"], text=True).splitlines()[0],
                 "flags": command[1:5]}
        if result.get("build", build) != build:
            raise ValueError("resumed binary/compiler differs")
        result["build"] = build

        import numpy as np
        from native import NativeOpening
        from opened_gradient import OpenedGradient, literal_trace, scalar_coordinate
        sys.path.insert(0, str(HERE.parent / "terminal"))
        from opened_terminal import OpenedTerminal, scalar_derivative_coordinate
        sys.path.insert(0, str(HERE.parent / "hessian/split_trace"))
        from contraction import SplitTraceHessian

        for case in range(len(result["cases"]), len(schedule)):
            spec = schedule[case]
            result["attempted_case"] = case
            checkpoint()
            start = cpu()
            kind, seed, prime = spec["kind"], spec["seed"], spec["prime"]
            traces = tuple(tuple(tuple(t) for t in word) for word in spec.get("traces", []))
            row = {"specification": spec}
            with NativeOpening(binary, seed, prime, spec.get("cache_entries", 96000)) as native:
                if kind in ("middle", "eviction"):
                    vector = native.middle(traces)
                    reference = OpenedGradient(seed, prime)
                    expected = reference.evaluate(traces)
                    reference.clear()
                    if not np.array_equal(vector, expected["coordinates"]):
                        raise ArithmeticError((case, "full middle vector differs"))
                    source = int(np.sum(vector * native.coefficients[4:16:2]) % prime)
                    literal = literal_trace.LiteralTrace(seed, prime, with_derivation=True)
                    scalar = literal.evaluate(traces)
                    literal.clear()
                    if source != expected["source"] or source != scalar.get(1, 0):
                        raise ArithmeticError((case, "generic middle source differs"))
                    _, action = native.middle_action(traces)
                    if action != expected["Q0"] or action != scalar.get(4, 0):
                        raise ArithmeticError((case, "generic middle action differs"))
                    checks = []
                    for coordinate in (0, 51, 156, 311):
                        value = scalar_coordinate(seed, prime, traces, coordinate)
                        if value != vector.reshape(-1)[coordinate]:
                            raise ArithmeticError((case, "literal middle coordinate", coordinate))
                        checks.append([coordinate, value])
                    row.update({"generic_source": source, "generic_Q0": action,
                                "literal_coordinate_checks": checks})
                elif kind == "terminal":
                    vector = native.terminal(traces)
                    source = native.scalar(traces)
                    reference = OpenedTerminal(seed, prime)
                    expected = reference.evaluate(traces)
                    reference.clear()
                    if not np.array_equal(vector, expected["first_jet_coordinates"]) or source != expected["source"]:
                        raise ArithmeticError((case, "full terminal vector/source differs"))
                    euler = int(np.sum(vector * native.coefficients[:4]) % prime)
                    if euler != 14 * source % prime:
                        raise ArithmeticError((case, "Euler identity differs"))
                    literal = literal_trace.LiteralTrace(seed, prime, with_derivation=False)
                    scalar = literal.evaluate(traces).get(0, 0)
                    literal.clear()
                    if source != scalar:
                        raise ArithmeticError((case, "literal terminal source differs"))
                    checks = []
                    for coordinate in (0, 51, 104, 207):
                        value = scalar_derivative_coordinate(seed, prime, traces, coordinate)
                        if value != vector.reshape(-1)[coordinate]:
                            raise ArithmeticError((case, "literal terminal coordinate", coordinate))
                        checks.append([coordinate, value])
                    row.update({"generic_source": source, "Euler_contraction": euler,
                                "literal_coordinate_checks": checks})
                elif kind == "action":
                    vector, action = native.middle_action(traces)
                    reference = OpenedTerminal(seed, prime)
                    expected = np.zeros((4, 52), dtype=np.int64)
                    expected_scalar = 0
                    for sign, target in literal_trace.derivative(traces):
                        part = reference.evaluate(target)
                        expected = (expected + sign * np.asarray(part["first_jet_coordinates"])) % prime
                        expected_scalar = (expected_scalar + sign * part["source"]) % prime
                    reference.clear()
                    if not np.array_equal(vector, expected) or action != expected_scalar:
                        raise ArithmeticError((case, "full differentiated middle action differs"))
                    euler = int(np.sum(vector * native.coefficients[:4]) % prime)
                    if euler != 14 * action % prime:
                        raise ArithmeticError((case, "action Euler identity differs"))
                    literal = literal_trace.LiteralTrace(seed, prime, with_derivation=True)
                    scalar = literal.evaluate(traces).get(4, 0)
                    literal.clear()
                    if scalar != action:
                        raise ArithmeticError((case, "literal action differs"))
                    row.update({"generic_Q0": action, "Euler_contraction": euler})
                elif kind == "partial":
                    word = tuple(tuple(token) for token in spec["word"])
                    vector = native.partial(word, spec["mask"])
                    reference = SplitTraceHessian(seed, prime)
                    expected = reference.partial(word, spec["mask"]).reshape(6, 52)
                    reference.clear()
                    if not np.array_equal(vector, expected):
                        raise ArithmeticError((case, "complete partial gradient differs"))
                else:
                    raise ValueError("unregistered case type")
                row["native_cache_statistics"] = native.statistics()
            row["coordinates"] = vector.astype(int).tolist()
            row["vector_sha256"] = digest(row["coordinates"])
            row["complete_coordinate_comparisons"] = int(vector.size)
            row["nonzero_coordinates"] = int(np.count_nonzero(vector))
            row["cpu_seconds"] = cpu() - start
            result["cases"].append(row)
            checkpoint()
            if prior_cpu + cpu() >= plan["total_cpu_cap_seconds"] - 12:
                raise TimeoutError("total self+compiler CPU allowance exhausted")
            if args.max_cases is not None and len(result["cases"]) - stage["first_case"] >= args.max_cases:
                result["status"] = "deliberately_interrupted"
                break
        else:
            result["status"] = "complete"
            result["complete_coordinate_comparisons"] = sum(row["complete_coordinate_comparisons"] for row in result["cases"])
            result["literal_coordinate_checks"] = sum(len(row.get("literal_coordinate_checks", [])) for row in result["cases"])
            result["scientific_sha256"] = digest([{k: v for k, v in row.items() if k != "cpu_seconds"} for row in result["cases"]])
    except TimeoutError as error:
        result["status"] = "stopped_at_registered_resource_cap"
        result["error"] = str(error)
    except BaseException as error:
        result["status"] = "failed_preserved_for_review"
        result["error"] = repr(error)
        checkpoint()
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        checkpoint()
    print(json.dumps({key: result.get(key) for key in ("status", "total_cpu_seconds", "peak_resident_memory_bytes",
                     "resume_count", "complete_coordinate_comparisons", "literal_coordinate_checks", "scientific_sha256")}), flush=True)


if __name__ == "__main__":
    main()
