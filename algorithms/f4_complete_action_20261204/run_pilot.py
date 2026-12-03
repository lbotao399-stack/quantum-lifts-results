"""Execute the published bounded literal F4 candidate profile.

This produces a partial research receipt, never a complete C04 certificate.
The process stops below its240CPU-second cap and keeps every attempted row.
"""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import resource
import signal
import sys
from time import perf_counter, process_time

from literal_trace import LiteralTrace, derivative, pilot_recipes

HERE = Path(__file__).resolve().parent
FROZEN_PLAN_SHA256 = "aab050da46a32a0af228456b7f362efd44328fa6a74084f3550f68faf592b1d1"
PUBLIC_PLAN_COMMIT = "d4e24a898bfbc3770c0a1daff61a0567ca79452d"


def rank(matrix, prime):
    values = [[int(x) % prime for x in row] for row in matrix]
    pivot = 0
    for column in range(len(values[0]) if values else 0):
        selected = next((row for row in range(pivot, len(values)) if values[row][column]), None)
        if selected is None:
            continue
        values[pivot], values[selected] = values[selected], values[pivot]
        inverse = pow(values[pivot][column], -1, prime)
        values[pivot] = [value * inverse % prime for value in values[pivot]]
        for row in range(pivot + 1, len(values)):
            value = values[row][column]
            if value:
                values[row] = [(a - value * b) % prime for a, b in zip(values[row], values[pivot])]
        pivot += 1
        if pivot == len(values):
            break
    return pivot


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "pilot-receipt.json")
    args = parser.parse_args()
    plan_path = HERE / "pilot-plan.json"
    if sha256(plan_path.read_bytes()).hexdigest() != FROZEN_PLAN_SHA256:
        raise ValueError("published plan changed")
    plan = json.loads(plan_path.read_text())
    profile = plan["bounded_initial_profile"]
    resource.setrlimit(resource.RLIMIT_AS, (profile["maximum_resident_memory_bytes"],) * 2)
    resource.setrlimit(resource.RLIMIT_CPU, (profile["maximum_total_cpu_seconds"],) * 2)
    cpu_started, wall_started = process_time(), perf_counter()
    recipes = pilot_recipes(profile["construction_seed"], profile["maximum_candidates_per_jet_content"])
    recipes.sort(key=lambda row: (row["index"], ("one_third", "two_second", "one_second", "first_only").index(row["jet_content"])))
    result = {"schema": "f4-literal-action-pilot-receipt-v1", "complete_C04": False,
              "status": "running", "plan_commit": PUBLIC_PLAN_COMMIT,
              "plan_sha256": FROZEN_PLAN_SHA256,
              "implementation_sha256": {name: sha256((HERE / name).read_bytes()).hexdigest()
                                        for name in ("run_pilot.py", "literal_trace.py", "native_jets.py")},
              "recipes": recipes, "points": [], "values": [], "attempted": [],
              "independent_symbolic_derivative_checks": [], "points_claimed": 0,
              "scope": "Bounded literal trace pilot. Unsaturated native spaces remain open; no complete rank, cohomology or performance gate is claimed."}

    def checkpoint():
        result["cpu_seconds"] = process_time() - cpu_started
        result["elapsed_seconds"] = perf_counter() - wall_started
        result["peak_resident_memory_bytes"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
        temporary = args.out.with_suffix(args.out.suffix + ".tmp")
        temporary.write_text(json.dumps(result, indent=2) + "\n")
        temporary.replace(args.out)

    def stop(signum, frame):
        raise TimeoutError("published bounded-profile CPU budget")

    signal.signal(signal.SIGPROF, stop)
    # Leave explicit headroom for writing the final durable checkpoint.
    signal.setitimer(signal.ITIMER_PROF, max(1, 230 - process_time()))
    checkpoint()
    try:
        for prime in profile["primes"]:
            for seed in profile["native_point_seeds"]:
                evaluator = LiteralTrace(seed, prime, with_derivation=True)
                result["points"].append(evaluator.input_receipt)
                for item in recipes:
                    start = process_time()
                    current = {"prime": prime, "seed": seed, "jet_content": item["jet_content"], "index": item["index"]}
                    result["attempted"].append(current)
                    checkpoint()
                    values = evaluator.source_and_action(item["traces"])
                    row = {**current, **values, "cpu_seconds": process_time() - start}
                    result["values"].append(row)
                    # A separate symbolic derivation changes the full14-slot
                    # recipe before any numerical evaluation.  In particular
                    # it tests the fixed slot signs for repeated epsilon groups.
                    if item["index"] == 0:
                        target = 1 if item["jet_content"] in ("one_third", "two_second") else 0
                        independent = sum(coefficient * evaluator.evaluate(traces).get(target, 0)
                                          for coefficient, traces in derivative(item["traces"])) % prime
                        if independent != values["Q0"]:
                            raise ArithmeticError((current, independent, values["Q0"]))
                        result["independent_symbolic_derivative_checks"].append({**current, "value": independent, "passed": True})
                    checkpoint()
                    print(json.dumps(row), flush=True)
                evaluator.clear()
        result["status"] = "complete_bounded_profile"
    except TimeoutError as error:
        result["status"] = "stopped_at_published_resource_cap"
        result["stop_reason"] = str(error)
    except BaseException as error:
        result["status"] = "failed_preserved_for_review"
        result["error"] = repr(error)
        checkpoint()
        raise
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)
        grouped = defaultdict(dict)
        for row in result["values"]:
            grouped[row["prime"], row["jet_content"]].setdefault(row["seed"], {})[row["index"]] = row["source"]
        result["sampled_rank_lower_bounds"] = []
        for (prime, content), rows in sorted(grouped.items()):
            common = sorted(set.intersection(*(set(row) for row in rows.values())))
            matrix = [[row[index] for index in common] for row in rows.values()]
            result["sampled_rank_lower_bounds"].append({"prime": prime, "jet_content": content,
                "points": len(rows), "common_candidates": common, "rank_lower_bound": rank(matrix, prime)})
        result["native_dimensions_not_yet_saturated"] = {"one_third": 904, "two_second": 9103, "one_second": 3720, "first_only": 704}
        checkpoint()
    print(json.dumps({key: result[key] for key in ("status", "cpu_seconds", "elapsed_seconds", "peak_resident_memory_bytes", "complete_C04")}), flush=True)


if __name__ == "__main__":
    main()
