"""Authenticate every published SU(3) stage against the frozen original receipts.

This is a certificate and coverage audit. It does not regenerate the 378
native action matrices or claim a new replay of their 1,739,328,032 entries.
"""
import argparse
import gzip
from hashlib import sha256
from io import BytesIO
import json
from math import prod
from pathlib import Path
import subprocess
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PIN = "c778cd7c3ceb72ad8082d791b2aee5f0df082164"
PRIME = 1000033
PACKET = ROOT / "algorithms/su3_coupled_rank_20261205/data/native-stages"
INPUTS = {
    "data/N4_SU3_j30_independent_residuals_20261118.json":
        "ebac8b013044e79a3b7bf246555b2c68d3207f2798a580a8f0059b4c0845beb9",
    "data/N4_SU3_j30_original_stages_p1000033.zip":
        "d46e9a0091c1b4fd423921e4ae22c71fa04e61b652eec7f2ce3b37aa119a87a0",
    "data/N4_SU3_j30_solution_receipts_20261118.zip":
        "b4b4e1df18bfa3666d5c0f9b09443d06e0087a41a78fcb742078f8e378a9557e",
}


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def original(path):
    raw = subprocess.check_output(["git", "-C", str(ROOT), "show", f"{PIN}:{path}"])
    require(sha256(raw).hexdigest() == INPUTS[path], "Frozen input changed: " + path)
    return raw


def read(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def npy_digest(array):
    stream = BytesIO()
    np.save(stream, array, allow_pickle=False)
    return sha256(stream.getvalue()).hexdigest()


def run():
    incidence = json.loads(original("data/N4_SU3_j30_independent_residuals_20261118.json"))
    archive = ZipFile(BytesIO(original("data/N4_SU3_j30_original_stages_p1000033.zip")))
    solutions = ZipFile(BytesIO(original("data/N4_SU3_j30_solution_receipts_20261118.zip")))
    names = sorted(n for n in archive.namelist() if n.startswith(("first/", "second/")))
    require(len(names) == 50, "The frozen archive does not contain all 50 stages")
    records = {(r["equation"], r["target"]): r for r in incidence["targets"]}
    require(len(records) == 50, "The original incidence inventory is incomplete")
    direct = read(PACKET / "direct-50.json")
    response = read(PACKET / "source-response-50.json")
    costs = read(PACKET / "full-costs.json.gz")
    require(costs["direct"] == direct and costs["source_response"] == response,
            "The cost packet refers to different complete-solve certificates")
    recovered = read(PACKET / "recovered-50.json.gz")
    discovered = read(PACKET / "discovered-50.json.gz")
    for report in (recovered, discovered):
        require(len(report["stages"]) == 50, "A solver stopped before the final target")
        require(report["archive_sha256"] == INPUTS["data/N4_SU3_j30_original_stages_p1000033.zip"],
                "The solver used another original archive")
    pivots = []
    first_pivots = []
    coverage = []
    for index, name in enumerate(names):
        original_stage = json.loads(archive.read(name))
        order = 1 if name.startswith("first/") else 2
        target = original_stage["manifest"]["target"]
        ref = records[order, target]
        new_pivots = original_stage["pivots"]
        require(original_stage.get("consistent", True), "An archived stage is inconsistent")
        require(len(new_pivots) == len(set(new_pivots)) == original_stage["rank"],
                "An original pivot list is incomplete or duplicated")
        require(not (set(pivots) & set(new_pivots)), "A variable is constrained twice")
        variables = 28311 if order == 1 else 77639
        require(original_stage["manifest"]["variables"] == variables and
                original_stage["manifest"]["prime"] == PRIME and
                all(0 <= p < variables for p in new_pivots), "The native variable convention changed")
        pivots.extend(new_pivots)
        if order == 1:
            first_pivots.extend(new_pivots)
        for method, report in (("archive-gauge", recovered), ("discovered", discovered)):
            stage = report["stages"][index]
            legacy = method == "archive-gauge" and index < 11 and "method" not in stage
            require(legacy or stage.get("method") == method, "Two elimination methods were not supplied")
            require((stage["order"], stage["target"], stage["rank_increment"], stage["evaluations"]) ==
                    (order, target, len(new_pivots), ref["coordinates"]), "A native stage is omitted or relabelled")
            for field in ("rows_sha256", "columns_sha256"):
                require(stage[field] == original_stage[field], "A normalized native chart changed")
            selected = stage["selected_evaluations"]
            require(len(selected) == len(set(selected)) == len(new_pivots) and
                    all(0 <= i < ref["coordinates"] for i in selected), "Invalid original evaluation minor")
            require(0 < stage["minor"] < PRIME, "A native rank witness vanishes")
            require(stage["chart_shape"][0] == len(new_pivots) and
                    stage["verified_entries"] % ref["coordinates"] == 0 and
                    stage["verified_entries"] >= ref["coordinates"] * stage["chart_shape"][1],
                    "The saved complete-chart coverage is inconsistent")
        coverage.append({"order": order, "target": target, "rank_increment": len(new_pivots),
                         "evaluations": ref["coordinates"], "matrices": len(ref["matrices"]),
                         "rows_sha256": original_stage["rows_sha256"],
                         "columns_sha256": original_stage["columns_sha256"]})
    require(len(first_pivots) == 18003 and len(pivots) == 50147, "The complete rank changed")
    free = np.setdiff1d(np.arange(77639, dtype="<i8"), np.asarray(pivots))
    first_free = np.setdiff1d(np.arange(28311, dtype="<i8"), np.asarray(first_pivots))
    for family, vector in (("first", first_free), ("second", free)):
        stored = np.load(BytesIO(solutions.read(f"{family}_solve_compact/free_variables.npy")), allow_pickle=False)
        require(np.array_equal(stored, vector), "The full original free-coordinate list changed")
    particular = np.load(BytesIO(solutions.read("second_solve_compact/particular.npy")), allow_pickle=False)
    require(len(particular) == 77639 and len(free) == 27492, "Some original coefficients were removed")
    require(npy_digest(free) == direct["free_indices_sha256"] and
            npy_digest(particular) == direct["particular_sha256"], "The two original solution digests changed")
    require(direct["targets"] == [{"order": r["order"], "target": r["target"],
                                   "coordinates": r["evaluations"], "matrices": r["matrices"]}
                                  for r in coverage], "The direct residual check omits a target")
    matrix_count = sum(len(r["matrices"]) for r in records.values())
    entries = sum(n * width for r in records.values() for _, _, _, n, width, _ in r["matrices"])
    evaluations = sum(r["coordinates"] for r in records.values())
    require((matrix_count, entries, evaluations) == (378, 1739328032, 100307), "Incomplete original matrix inventory")
    require((direct["original_matrices"], direct["original_matrix_entries"], direct["zero_solution_residuals"]) ==
            (matrix_count, entries, 4 * evaluations), "Incomplete archived direct substitution")
    for report in (recovered, discovered):
        require(sum(s["verified_entries"] for s in report["stages"]) == report["verified_entries"] == 4889240847,
                "The complete reduced-entry count changed")
        require(prod(s["minor"] for s in report["stages"]) % PRIME == report["ordered_native_minor"] == 926115,
                "The full ordered native minor changed")
        require(report["archived_solutions"]["second"]["free_variables_sha256"] == direct["free_indices_sha256"] and
                report["archived_solutions"]["second"]["particular_sha256"] == direct["particular_sha256"],
                "A complete solve has another affine certificate")
    pairings = response["covector_pairings_with_native_sources"]
    require(len(pairings) == 3 and all(len(row) == 4 and row[3] == 0 and sum(row[:3]) % PRIME == 0
                                     for row in pairings),
            "The original relative source amplitudes fail a separating covector")
    minor = (pairings[0][0] * pairings[1][1] - pairings[0][1] * pairings[1][0]) % PRIME
    require(minor == response["source_minor_mod_1000033"] == 179826, "The source separating minor vanished")
    return {"schema": "pr8-su3-complete-stage-audit-v1", "source_commit": PIN,
            "input_sha256": INPUTS, "passed": True, "fresh_native_action_matrices": False,
            "fresh_native_elimination": False, "authenticated_stages_per_solver": 50,
            "authenticated_normalized_arrays": 200, "native_variables": 77639,
            "rank": 50147, "free_coordinates": len(free), "original_matrix_count": matrix_count,
            "original_matrix_entries": entries, "original_evaluations": evaluations,
            "archived_direct_zero_residuals": 4 * evaluations,
            "archived_reduced_entries_per_solver": 4889240847,
            "ordered_native_minor": 926115, "source_separating_minor": minor,
            "free_indices_sha256": npy_digest(free), "particular_sha256": npy_digest(particular),
            "stages": coverage}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    result = run()
    if args.write:
        args.write.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k not in ("input_sha256", "stages")}, indent=2))
