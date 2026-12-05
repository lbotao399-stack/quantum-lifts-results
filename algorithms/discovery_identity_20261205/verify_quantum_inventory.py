#!/usr/bin/env python3
"""Independent stable character controls by closed superforms and recurrence.

Trace length Y corresponds to cyclic degree Y-1. At positive coordinate
weight the polynomial super de Rham complex is exact, so its shifted cyclic
quotient has dimension ker(d:Omega^Y -> Omega^(Y+1)). The alternating tail
computes that dimension. The multitrace coefficients are then recovered
from the logarithmic derivative with respect to Y, rather than the
producer's binomial factor multiplication.
"""
from collections import Counter
from functools import lru_cache
import argparse
import hashlib
from itertools import product
import json
from pathlib import Path
import resource
import time


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def closed_superform_dimension(weight, length):
    if length < 1 or not any(weight):
        return 0
    dimensions = Counter()
    for plus, minus in product((0, 1), repeat=2):
        if plus > weight[0] or minus > weight[1]:
            continue
        for theta in product((0, 1), repeat=3):
            if any(theta[i] > weight[i + 2] for i in range(3)):
                continue
            degree = plus + minus + sum(weight[i + 2] - theta[i] for i in range(3))
            dimensions[degree] += 1
    result = sum((-1) ** (degree - length) * count
                 for degree, count in dimensions.items() if degree >= length)
    if result < 0:
        raise ArithmeticError((weight, length, result))
    return result


def full_root_differences(weight):
    # The complete dotted positive root and the three flavour positive roots.
    roots = ((1, -1, 0, 0, 0), (0, 0, 1, -1, 0),
             (0, 0, 0, 1, -1), (0, 0, 1, 0, -1))
    terms = Counter()
    for subset in product((0, 1), repeat=4):
        shifted = tuple(weight[i] + sum(subset[j] * roots[j][i] for j in range(4))
                        for i in range(5))
        if min(shifted) >= 0:
            terms[shifted] += (-1) ** sum(subset)
    return {key: value for key, value in terms.items() if value}


def stable_dimension(weight, length):
    differences = full_root_differences(tuple(weight))
    maximum = tuple(max(value[i] for value in differences) for i in range(5))
    derivative = Counter()
    connected = 0
    for native_weight in product(*(range(value + 1) for value in maximum)):
        for size in range(2, min(length, sum(native_weight)) + 1, 2):
            count = closed_superform_dimension(native_weight, size)
            if not count:
                continue
            connected += 1
            parity = (size + sum(native_weight[2:])) % 2
            degree = (size,) + native_weight
            largest = min(bound // value for bound, value in zip((length,) + maximum, degree) if value)
            for multiple in range(1, largest + 1):
                key = tuple(multiple * value for value in degree)
                derivative[key] += size * count * (-1) ** ((multiple + 1) * parity)
    derivative = sorted((key, value) for key, value in derivative.items() if value)

    @lru_cache(None)
    def coefficient(target):
        if target[0] == 0:
            return int(not any(target))
        numerator = 0
        for degree, value in derivative:
            if degree[0] > target[0]:
                break
            if all(x <= y for x, y in zip(degree, target)):
                numerator += value * coefficient(tuple(y - x for x, y in zip(degree, target)))
        if numerator % target[0]:
            raise ArithmeticError(("nonintegral logarithmic recurrence", target, numerator))
        return numerator // target[0]

    terms = [{"weight": value, "sign": sign,
              "weight_multiplicity": coefficient((length,) + value)}
             for value, sign in sorted(differences.items())]
    result = sum(row["sign"] * row["weight_multiplicity"] for row in terms)
    if result < 0:
        raise ArithmeticError((weight, length, result))
    return {"weight": weight, "length": length, "dimension": result,
            "root_difference_terms": terms, "connected_multidegrees": connected,
            "recurrence_states": coefficient.cache_info().currsize}


def run(registration, producer):
    registration = Path(registration)
    producer = Path(producer) if producer is not None else None
    frozen = json.loads(registration.read_text())
    if frozen["schema"] != "native-quantum-inventory-control-registration-v1":
        raise ValueError("Wrong control domain.")
    observed = json.loads(producer.read_text()) if producer is not None else None
    if observed is not None:
        if observed["passed"] is not True or observed["registration_sha256"] != sha256(registration):
            raise ValueError("Producer is not a passing receipt for this registration.")
        for entry in observed["source_files"]:
            if sha256(ROOT / entry["path"]) != entry["sha256"]:
                raise ValueError(("changed producer input", entry["path"]))
    limits = frozen["resource_limits"]
    resource.setrlimit(resource.RLIMIT_CPU, (limits["CPU_seconds"], limits["CPU_seconds"] + 1))
    resource.setrlimit(resource.RLIMIT_AS, (limits["address_space_bytes"], limits["address_space_bytes"]))
    wall, cpu = time.monotonic_ns(), time.process_time_ns()
    results = []
    for control in frozen["stable_cohomology_controls"]:
        result = stable_dimension(control["weight"], control["length"])
        actual = result["dimension"]
        old = next(row for row in observed["stable_controls"] if row["name"] == control["name"]) if observed is not None else None
        producer_value = old["dimensions"][str(control["length"])] if old is not None else None
        passed = actual == control["expected"] and (producer_value is None or actual == producer_value)
        results.append({"name": control["name"], "passed": passed, "expected": control["expected"],
                        "producer_dimension": producer_value, **result})
    return {"passed": all(row["passed"] for row in results), "method": "Positive-weight exact super de Rham alternating tail; even connected trace projection; logarithmic derivative recurrence; complete positive-root differences.",
            "stable_controls": results,
            "registration_sha256": sha256(registration), "producer_sha256": sha256(producer) if producer is not None else None,
            "verifier_sha256": sha256(Path(__file__)),
            "resources": {"wall_ns": time.monotonic_ns() - wall,
                          "CPU_ns": time.process_time_ns() - cpu,
                          "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024},
            "scope": "Independent stable character computation only. The terminal Cartan and literal reversal controls are not reclassified as independently replayed by this receipt.",
            "score_claim": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registration", type=Path, required=True)
    parser.add_argument("--producer", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.registration, args.producer)
    args.out.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(json.dumps({"passed": result["passed"], "resources": result["resources"],
                      "dimensions": [row["dimension"] for row in result["stable_controls"]]}))
