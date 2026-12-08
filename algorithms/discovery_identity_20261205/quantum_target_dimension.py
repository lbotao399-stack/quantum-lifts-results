#!/usr/bin/env python3
"""Exact second-residual cohomology dimension from complete characters.

At Y=2N+2, universal Cartan is injective on the first identity space by
the complete minimal-Pfaffian leading-pair projection. At the adjacent
odd all-linear length, both Q0 and universal Cartan vanish. The complete
finite H dimension is therefore stable H plus the terminal identity
dimension minus the first identity dimension. No identity basis is needed.
"""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import sys
import time

from quantum_inventory import stable_highest_weight


ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def second_target_dimension(rank):
    if rank < 3:
        raise ValueError("Only the registered generic N>=3 symplectic family is supported.")
    sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
    import sp3_native as native
    weight = (3, 3, 2 * rank - 3, 0, 0)
    length = 2 * rank + 2
    assert length == 2 * rank + 2
    assert sum(weight) == length + 1 and (length + 1) % 2 == 1
    stable_rank = length + 1
    rows = []
    for current in (length, length + 1):
        stable_parts = native.dimensions(weight, current, stable_rank)
        finite_parts = native.dimensions(weight, current, rank)
        stable, finite = sum(stable_parts.values()), sum(finite_parts.values())
        if finite > stable:
            raise ArithmeticError("Finite character exceeds the full stable character.")
        rows.append({"length": current, "stable_dimension": stable,
                     "finite_dimension": finite, "identity_dimension": stable - finite,
                     "stable_fermion_pieces": stable_parts, "finite_fermion_pieces": finite_parts})
    stable_h = stable_highest_weight(weight, [length])["dimensions"][str(length)]
    finite_h = stable_h + rows[1]["identity_dimension"] - rows[0]["identity_dimension"]
    if finite_h < 0:
        raise ArithmeticError("The complete character/theorem dimension is negative.")
    return {"rank": rank, "weight": weight, "length": length,
            "stable_colour_rank_used": stable_rank, "complete_characters": rows,
            "stable_cohomology_dimension": stable_h, "finite_cohomology_dimension": finite_h,
            "joint_rank_on_first_identity_space": rows[0]["identity_dimension"],
            "joint_rank_on_terminal_identity_space": 0,
            "exact_formula": "finite_H = stable_H + terminal_I - first_I",
            "proof_conditions": {"first_identity_length": True,
                "complete_SFT_leading_pair_projection": "REVIEW_PRIMITIVE_ROUTE.md, first-identity module proof",
                "universal_Cartan_top_coefficient": 2 ** (rank + 1),
                "terminal_letters_all_linear": True, "terminal_length_odd": True,
                "terminal_Q0_exactly_zero": True, "terminal_universal_Cartan_exactly_zero": True},
            "scope": "Exact complete second-residual cohomology dimension; finite Cartan faithfulness still requires a matching actual finite Cartan minor.",
            "source_files": native.source_inputs() + [
                {"path": str(path.relative_to(ROOT)), "sha256": digest(path)} for path in
                [Path(__file__).resolve(), HERE / "quantum_inventory.py", HERE / "REVIEW_PRIMITIVE_ROUTE.md", HERE / "REVIEW_STABLE_REVERSAL.md"]],
            "score_claim": 0}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rank", type=int, required=True)
    parser.add_argument("--registration", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    registration = json.loads(args.registration.read_text()) if args.registration else None
    if registration:
        if registration["target"]["rank"] != args.rank:
            raise ValueError("Rank differs from the frozen existing-control domain.")
        cap = registration["resource_policy"]
        resource.setrlimit(resource.RLIMIT_CPU, (cap["CPU_seconds"], cap["CPU_seconds"] + 1))
        resource.setrlimit(resource.RLIMIT_AS, (cap["address_space_bytes"], cap["address_space_bytes"]))
    wall, cpu = time.monotonic_ns(), time.process_time_ns()
    result = second_target_dimension(args.rank)
    result["resources"] = {"wall_ns": time.monotonic_ns() - wall,
                           "CPU_ns": time.process_time_ns() - cpu,
                           "peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024}
    if registration:
        actual = {"stable_middle": result["complete_characters"][0]["stable_dimension"],
                  "finite_middle": result["complete_characters"][0]["finite_dimension"],
                  "stable_terminal": result["complete_characters"][1]["stable_dimension"],
                  "finite_terminal": result["complete_characters"][1]["finite_dimension"],
                  "stable_H": result["stable_cohomology_dimension"],
                  "finite_H": result["finite_cohomology_dimension"]}
        result["registration_sha256"] = digest(args.registration)
        result["comparison"] = {key: actual[key] == value for key, value in registration["expected"].items()}
        result["passed"] = all(result["comparison"].values())
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"finite_cohomology_dimension": result["finite_cohomology_dimension"],
                      "complete_characters": result["complete_characters"], "resources": result["resources"]}))


if __name__ == "__main__":
    main()
