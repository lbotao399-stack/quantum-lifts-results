"""Complete symplectic finite-identity quotient and all literal representatives.

Inputs contain only the group, complete native degree and generic guards.
Complete raw identities are generated in full polynomial coordinates;
no leading-coordinate mode, trace-count cutoff or highest projector is used.
This constructs classical fortuity.  Primitive independence, novelty and a
complete quantum decision remain separately required, as does independent
replay of the complete finite-identity/quotient certificates.
"""
from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import argparse
import gzip
import hashlib
import io
import json
import resource
import sys
import time
import traceback

import factored_native_primitive
import full_native_primitive

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/discovery_identity_20261205"))
import identity_source
import identity_quotient


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save(path, value, maximum_bytes):
    path = Path(path)
    if path.exists():
        raise FileExistsError("Preserve the earlier complete or partial artifact: " + str(path))
    raw = (json.dumps(value, sort_keys=True, separators=(",", ":")) + "\n").encode()
    if len(raw) > maximum_bytes:
        raise identity_source.Unresolved("The full exact output exceeds its declared byte guard.")
    if path.suffix == ".gz":
        stream = io.BytesIO()
        with gzip.GzipFile(filename="", fileobj=stream, mode="wb", mtime=0) as archive:
            archive.write(raw)
        encoded = stream.getvalue()
    else:
        encoded = raw
    path.write_bytes(encoded)
    return {"sha256": hashlib.sha256(encoded).hexdigest(), "uncompressed_sha256": hashlib.sha256(raw).hexdigest(),
            "bytes": len(encoded), "uncompressed_bytes": len(raw)}


def read_input(path):
    data = json.loads(Path(path).read_text())
    required = {"group", "rank", "weight", "source_length"}
    allowed = required | {"prime", "seed", "extra_port_recipes", "primitive_guards", "maximum_artifact_bytes"}
    if set(data) - allowed or not required <= set(data):
        raise ValueError("Only complete task degrees and generic resource parameters are accepted.")
    if data["group"] != "Sp" or type(data["rank"]) is not int or data["rank"] < 3:
        raise ValueError("This complete native backend supports Sp(rank)=USp(2rank), rank>=3 only.")
    weight = data["weight"]
    if (len(weight) != 5 or any(type(value) is not int or value < 0 for value in weight)
            or weight[0] < weight[1] or not weight[2] >= weight[3] >= weight[4]):
        raise ValueError("The complete even highest-weight sector requires five nonnegative dominant charges.")
    if type(data["source_length"]) is not int or data["source_length"] < 0:
        raise ValueError("The native source length must be nonnegative.")
    return data


def full_packet(packet):
    receipt = packet["receipt"]
    if (receipt.get("complete") is not True or receipt.get("leading_coordinate_mode") is not False
            or receipt.get("projection_only") is not False
            or receipt.get("minimum_retained_trace_count") != 0
            or receipt.get("exact_highest_lifts") != receipt.get("complete_highest_identity_dimension")
            or receipt.get("full_source_identity_rows_expanded") != receipt.get("raw_identity_dimension")):
        raise ValueError("The pipeline requires every full raw identity and every exact highest lift.")
    for block in packet["blocks"]:
        if block.get("raising_minor_coordinates") != "complete-polynomial":
            raise ValueError("A discarded-coordinate raising packet is forbidden.")


def encode_coefficients(row):
    return [[index, str(value)] for index, value in sorted(row.items())]


def run(input_path, output):
    data = read_input(input_path)
    output = Path(output)
    if output.exists() and any(output.iterdir()):
        raise FileExistsError("The task output must be empty; preserve every earlier attempt.")
    output.mkdir(parents=True, exist_ok=True)
    started, cpu = time.monotonic_ns(), time.process_time_ns()
    maximum_bytes = data.get("maximum_artifact_bytes", 1073741824)
    if type(maximum_bytes) is not int or maximum_bytes < 1:
        raise ValueError("A positive artifact-byte guard is required.")
    source_length, weight, rank = data["source_length"], tuple(data["weight"]), data["rank"]
    stage = "source-identities"
    try:
        parameters = {"prime": data.get("prime", 1000003), "seed": data.get("seed", 41611),
                      "extra_recipes": data.get("extra_port_recipes", 1024), "exact": True,
                      "q_image": False, "leading": False, "decorated": True,
                      "minimum_traces": 0, "projection_only": False}
        previous = identity_source.build(rank, weight, source_length, output / "source-identities", **parameters)
        full_packet(previous)
        stage = "target-identities"
        following = identity_source.build(rank, weight, source_length + 1, output / "target-identities", **parameters)
        full_packet(following)
        stage = "complete-fortuitous-quotient"
        quotient = identity_quotient.solve(output / "source-identities/identity_packet.json.gz",
            output / "target-identities/identity_packet.json.gz", output / "quotient", exact_positive=True)
        receipt = quotient["receipt"]
        if receipt.get("status") not in {"proved-zero", "proved-relation-quotient"}:
            raise identity_source.Unresolved("The complete exact quotient is unresolved.")
        dimension = receipt["fortuitous_dimension"]
        representatives, artifacts, common_family = [], {}, None
        native = identity_source.native
        for index, (encoded_relation, encoded_detector) in enumerate(zip(
                quotient.get("fortuitous_relation_representatives", []),
                quotient.get("identity_boundary_separating_functionals", []))):
            stage = "complete-formal-primitive-" + str(index)
            relation = {native.decoded(word): Fraction(value) for value, word in encoded_relation}
            detector = {native.decoded(word): Fraction(value) for value, word in encoded_detector}
            solved = factored_native_primitive.solve(relation, weight, source_length, native=native,
                                                       **data.get("primitive_guards", {}))
            if solved["status"] != "solved":
                raise identity_source.Unresolved("The certified relation has no constructed complete highest primitive.")
            primitive = solved["particular_native_polynomial"]
            if native.q(primitive) != relation:
                raise AssertionError("The literal finite closure identity differs.")
            pairing = sum((value * detector.get(word, 0) for word, value in relation.items()), Fraction(0))
            if pairing != 1:
                raise AssertionError("The complete fortuity separating pairing differs from its exact unit.")
            family = {"source_words": [native.encoded(word) for word in solved["source_words"]],
                "source_columns": solved["source_columns"], "complete_joint_rank": solved["rank"],
                "homogeneous_dimension": solved["homogeneous_dimension"],
                "homogeneous_coefficients": [encode_coefficients(row)
                                               for row in solved["homogeneous_coefficients"]],
                "scope": "All formal homogeneous solutions of Q0 primitive=the fixed literal relation and all three raising equations; finite-identity equivalence remains fully recorded in the separate quotient packet."}
            if common_family is None:
                common_family = family
                artifacts["complete-formal-homogeneous-family.json.gz"] = save(
                    output / "complete-formal-homogeneous-family.json.gz", family, maximum_bytes)
            elif family != common_family:
                raise AssertionError("The target-independent complete formal homogeneous family changed.")
            representatives.append({"relation_index": index, "native_primitive": identity_source.encode(primitive),
                "native_relation": encoded_relation, "complete_relation_detector": encoded_detector,
                "particular_coefficients": encode_coefficients(solved["particular_coefficients"]),
                "complete_literal_Q0_equal": True, "complete_raising_equations_zero": True,
                "exact_fortuity_pairing": str(pairing)})
            print(json.dumps({"stage": stage, "native_terms": len(primitive),
                              "homogeneous_dimension": solved["homogeneous_dimension"]}), flush=True)
        if len(representatives) != dimension:
            raise AssertionError("Not every class in the complete fortuitous quotient received a literal representative.")
        artifacts["classical-representatives.json.gz"] = save(
            output / "classical-representatives.json.gz", representatives, maximum_bytes)
        sources = {}
        for module in tuple(sys.modules.values()):
            filename = getattr(module, "__file__", None)
            if filename:
                path = Path(filename).resolve()
                if path.is_relative_to(ROOT) and path.suffix == ".py":
                    sources[str(path.relative_to(ROOT))] = digest(path)
        result = {"schema": "complete-full-identity-fortuity-and-primitives-v1", "passed": True,
            "group": "Sp", "rank": rank, "weight": weight, "source_length": source_length,
            "fortuitous_dimension": dimension, "literal_representatives": len(representatives),
            "source_identity_dimension": previous["receipt"]["complete_highest_identity_dimension"],
            "target_identity_dimension": following["receipt"]["complete_highest_identity_dimension"],
            "complete_full_identity_coordinates": True, "all_formal_homogeneous_primitive_directions_retained": True,
            "input_sha256": digest(input_path), "source_sha256": sources, "artifacts": artifacts,
            "quotient_packet_sha256": digest(output / "quotient/quotient_packet.json.gz"),
            "wall_ns": time.monotonic_ns() - started, "CPU_ns": time.process_time_ns() - cpu,
            "process_peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
            "scope": "Complete classical fortuitous quotient by the full stable specialization image, and literal representatives with exact separating functionals. This is not by itself the full even-length finite cohomology.",
            "independent_full_replay_required": True, "primitive_descendant_and_product_independence_claim": False,
            "novelty_claim": False, "quantum_lift_claim": False, "Pro_budget_trial_claim": False, "score_claim": 0}
        save(output / "pipeline-receipt.json", result, maximum_bytes)
        return result
    except Exception as error:
        failure = {"schema": "complete-full-identity-pipeline-incomplete-v1", "passed": False,
            "stage": stage, "status": "unknown", "error_type": type(error).__name__, "error": str(error),
            "traceback": traceback.format_exc(), "input_sha256": digest(input_path),
            "wall_ns": time.monotonic_ns() - started, "CPU_ns": time.process_time_ns() - cpu,
            "process_peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
            "score_claim": 0}
        (output / "incomplete.json").write_text(json.dumps(failure, indent=2, sort_keys=True) + "\n")
        raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.input, args.output)
    print(json.dumps({key: result[key] for key in ("passed", "fortuitous_dimension", "literal_representatives", "wall_ns")}))
