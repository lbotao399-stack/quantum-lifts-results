"""Authenticate native vectors and check rank certificates without elimination."""
import argparse
import gzip
from hashlib import sha256
import importlib.util
import json
import os
from pathlib import Path
import random
import resource
from time import process_time

HERE = Path(__file__).resolve().parent


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def left_associated(values):
    total = 0.0
    for value in values:
        total = total + value
    return total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    started = process_time()
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    resource.setrlimit(resource.RLIMIT_AS, (2147483648,) * 2)
    resource.setrlimit(resource.RLIMIT_CPU, (600, 600))
    import numpy as np

    registration_bytes = (HERE / "registration.json").read_bytes()
    registration = json.loads(registration_bytes)
    for name, expected in registration["files"].items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    plan = json.loads((HERE / "plan.json").read_text())
    bank = json.loads((HERE / "candidates.json").read_text())
    result = json.loads((args.directory / "receipt.json").read_text())
    assert result["checkpoint_sha256"] == digest({k: v for k, v in result.items() if k != "checkpoint_sha256"})
    assert result["registration_sha256"] == sha256(registration_bytes).hexdigest()
    assert result["points_claimed"] == 0 and result["complete_C04"] is False
    assert result["status"] in ("deliberately_interrupted", "checkpointed", "saturated", "finite_bank_exhausted", "registered_resource_cap", "validation_complete")
    assert result["scientific_sha256"] == digest({key: result[key] for key in
        ("phase", "prime", "registration_sha256", "completed_candidates", "batches", "certificate", "certificates", "complete_terminal_basis")})
    prime = result["prime"]
    if result["phase"] == "primary":
        assert prime == plan["primary_prime"]
        assert result["schedule"] == plan["evaluation_order"]
        cap = plan["resources"]["cumulative_primary_CPU_seconds"]
    else:
        primary = json.loads((args.directory.parent / "primary/receipt.json").read_text())
        assert primary["checkpoint_sha256"] == digest({k: v for k, v in primary.items() if k != "checkpoint_sha256"})
        assert result["primary_checkpoint_sha256"] == primary["checkpoint_sha256"]
        assert prime == plan["validation_prime"]
        assert result["schedule"] == primary["certificate"]["candidate_ids"]
        cap = plan["resources"]["cumulative_validation_CPU_seconds"]
    count = result["completed_candidates"]
    values = np.zeros((count, 1040), dtype=np.int64)
    scalars = np.zeros((count, 5), dtype=np.int64)
    ids = []
    gram_controls = []

    def read_array(record, shape):
        compressed = (args.directory / record["file"]).read_bytes()
        assert sha256(compressed).hexdigest() == record["file_sha256"]
        raw = gzip.decompress(compressed)
        assert sha256(raw).hexdigest() == record["raw_sha256"] and len(raw) == record["raw_bytes"]
        array = np.frombuffer(raw, dtype="<u2").reshape(shape).astype(np.int64)
        assert np.all(array < prime)
        return array

    for record in result["batches"]:
        first, last = record["first_position"], record["last_position"]
        assert first == len(ids) and 0 < last - first <= 32
        assert record["file"] == f"block-{first:05d}-{last:05d}.u16.gz"
        assert record["candidate_ids"] == result["schedule"][first:last]
        block = read_array(record, (last - first, 1040))
        values[first:last] = block
        assert np.asarray(record["scalar_values"]).shape == (last - first, 5)
        scalars[first:last] = record["scalar_values"]
        assert np.all(scalars[first:last] >= 0) and np.all(scalars[first:last] < prime)
        assert record["nonzero_coordinates"] == [int(np.count_nonzero(row)) for row in block]
        assert record["Euler_checks"] == 5 * (last - first)
        assert record["flavour_checks"] == 65 * (last - first)
        assert record["gauge_checks"] == 260 * (last - first)
        ids.extend(record["candidate_ids"])
        if any(bank["candidates"][i]["kind"] == "gram_determinant_product" for i in record["candidate_ids"]):
            assert len(record["gram_dual_controls"]) == 40
            gram_position = next(first + i for i, c in enumerate(record["candidate_ids"])
                                 if bank["candidates"][c]["kind"] == "gram_determinant_product")
            expected = [(point, coordinate) for point in range(5) for coordinate in (0, 51, 52, 103, 104, 155, 156, 207)]
            assert [(point, coordinate) for point, coordinate, value in record["gram_dual_controls"]] == expected
            for point, coordinate, value in record["gram_dual_controls"]:
                assert value == values[gram_position, point * 208 + coordinate]
            gram_controls.extend(record["gram_dual_controls"])
        else:
            assert not record["gram_dual_controls"]
    assert len(ids) == count and ids == result["schedule"][:count]

    spec = importlib.util.spec_from_file_location("f4_native_independent_directions", HERE.parent / "middle_native/verify.py")
    audit = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(audit)
    sparse = json.loads(gzip.decompress((HERE / "../../f4_resume_20261204/native26.json.gz").read_bytes()))["matrices"]
    entries_reconstructed = 0
    point_relations = []
    for point, seed in enumerate(plan["point_seeds"]):
        rng = random.Random(seed)
        coefficients = [[rng.randrange(-3, 4) for _ in range(52)] for _ in range(20)]
        _, gauge, entries = audit.native_directions(coefficients, sparse, prime)
        entries_reconstructed += entries
        gauge_array = np.asarray(gauge, dtype=np.int64)
        gradients = values[:, point * 208:(point + 1) * 208].reshape(count, 4, 52)
        flavour = gradients @ np.asarray(coefficients[:4], dtype=np.int64).T % prime
        for j, weight in enumerate((4, 4, 4, 2)):
            assert np.array_equal(flavour[:, j, j], weight * scalars[:, point] % prime)
        for j in range(4):
            for i in range(4):
                if i != j and (j == 3 or i < 3):
                    assert not np.any(flavour[:, j, i])
        assert np.array_equal(sum(flavour[:, i, i] for i in range(4)) % prime, 14 * scalars[:, point] % prime)
        assert not np.any(gradients.reshape(count, 208) @ gauge_array.T % prime)
        relations = [row[:] for row in gauge]
        for j in range(4):
            for i in range(4):
                if i != j and (j == 3 or i < 3):
                    row = [0] * 208
                    row[52 * j:52 * (j + 1)] = coefficients[i]
                    relations.append(row)
        for j, weight in ((1, 4), (2, 4), (3, 2)):
            row = [0] * 208
            row[:52] = [-weight * value for value in coefficients[0]]
            row[52 * j:52 * (j + 1)] = [4 * value for value in coefficients[j]]
            relations.append(row)
        point_relations.append({"seed": seed, "gauge_rank": len(audit.pivots(gauge, prime)),
                                "gauge_plus_flavour_rank": len(audit.pivots(relations, prime))})

    certificate = result["certificate"]
    assert certificate == result["certificates"][-1]
    for earlier in result["certificates"]:
        for key in ("minor", "inverse"):
            read_array(earlier[key], (earlier["rank"], earlier["rank"]))
    rank = certificate["rank"]
    assert certificate["candidate_count"] == count and certificate["prime"] == prime
    assert 0 < rank <= plan["required_terminal_dimension"]
    positions, functionals = certificate["candidate_positions"], certificate["functional_positions"]
    assert len(positions) == len(functionals) == rank
    assert positions == sorted(set(positions)) and functionals == sorted(set(functionals))
    assert all(0 <= i < count for i in positions) and all(0 <= i < 1040 for i in functionals)
    assert certificate["candidate_ids"] == [ids[i] for i in positions]
    basis = values[positions]
    minor = read_array(certificate["minor"], (rank, rank))
    inverse = read_array(certificate["inverse"], (rank, rank))
    assert np.array_equal(minor, basis[:, functionals])
    assert rank * (prime - 1) ** 2 < 2**63
    identity = np.eye(rank, dtype=np.int64)
    assert np.array_equal(minor @ inverse % prime, identity)
    assert np.array_equal(inverse @ minor % prime, identity)
    reconstructed_rows = 0
    for first in range(0, count, 32):
        original = values[first:first + 32]
        combination = original[:, functionals] @ inverse % prime
        rebuilt = combination @ basis % prime
        assert np.array_equal(rebuilt, original), "sampled frame rank exceeds retained certificate"
        reconstructed_rows += len(original)
    assert reconstructed_rows == count
    assert result["complete_terminal_basis"] == (rank == plan["required_terminal_dimension"])
    assert result["rank_checks"][-1]["candidate_count"] == count and result["rank_checks"][-1]["rank"] == rank
    assert result["total_cpu_seconds"] <= cap and result["peak_resident_memory_bytes"] <= plan["resources"]["hard_address_space_bytes"]
    assert result["task_data_bytes_before_receipt_write"] <= plan["resources"]["maximum_task_bytes"]
    assert result["resume_count"] == len(result["stages"]) - 1
    assert result["total_cpu_seconds"] == left_associated(stage["cpu_seconds"] for stage in result["stages"])
    assert result["stages"][0]["first_candidate"] == 0 and result["stages"][-1]["completed_candidates"] == count
    for previous, current in zip(result["stages"], result["stages"][1:]):
        assert previous["completed_candidates"] == current["first_candidate"]
    if result["status"] == "saturated":
        assert rank == 704 and result["phase"] == "primary"
    if result["status"] in ("finite_bank_exhausted", "validation_complete"):
        assert count == len(result["schedule"])
    report = {"schema": "f4-native-terminal-bank-independent-rank-check-v1", "passed": True,
              "checkpoint_sha256": result["checkpoint_sha256"], "scientific_sha256": result["scientific_sha256"],
              "phase": result["phase"], "prime": prime, "attempted_candidates": count, "sampled_matrix_rank": rank,
              "complete_terminal_basis": rank == 704, "complete_C04": False, "points_claimed": 0,
              "native_gradient_coordinates_authenticated": count * 1040,
              "independent_inverse_product_entry_checks": 2 * rank * rank,
              "sampled_frame_entries_reconstructed": count * 1040,
              "Euler_checks": count * 5, "flavour_checks": count * 65, "gauge_checks": count * 260,
              "full_commutator_matrix_entries_reconstructed": entries_reconstructed,
              "pointwise_relation_ranks": point_relations, "Gram_dual_controls_authenticated": len(gram_controls),
              "independent_checker_CPU_seconds": process_time() - started,
              "independent_checker_peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
              "scope": "No elimination library used: full inverse products prove independence and every sampled row reconstructs from the retained basis. Rank below704 does not bound the full invariant or trace-polynomial space."}
    output = args.out or (args.directory / "verification.json")
    output.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps(report, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
