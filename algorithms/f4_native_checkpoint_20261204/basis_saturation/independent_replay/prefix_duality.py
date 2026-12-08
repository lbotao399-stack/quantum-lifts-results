"""Verify an explicit dual for the separately reconstructed native prefix.

This post-replay certificate check evaluates no new cochain and performs no
elimination. Its original coordinate functionals and inverse matrix are the
already retained primary certificate. The first N rows of that minor times
the first N columns of its inverse must be the N-by-N identity.
"""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
from time import process_time


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def authenticate(path):
    value = json.loads(path.read_text())
    assert value["checkpoint_sha256"] == digest({k: v for k, v in value.items() if k != "checkpoint_sha256"})
    return value


def raw_block(directory, record):
    compressed = (directory / record["file"]).read_bytes()
    assert sha256(compressed).hexdigest() == record["file_sha256"]
    raw = gzip.decompress(compressed)
    assert sha256(raw).hexdigest() == record["raw_sha256"]
    return raw


def main():
    started = process_time()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--replay", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_AS, (2147483648,) * 2)
    resource.setrlimit(resource.RLIMIT_CPU, (30, 30))
    import numpy as np

    primary = authenticate(args.results / "primary/receipt.json")
    replay = authenticate(args.replay)
    assert replay["status"] in ("complete", "registered_resource_cap")
    assert replay["inputs"]["primary_checkpoint_sha256"] == primary["checkpoint_sha256"]
    assert replay["schedule"] == primary["certificate"]["candidate_ids"]
    registration_bytes = (args.replay.parent / "registration.json").read_bytes()
    assert sha256(registration_bytes).hexdigest() == replay["inputs"]["registration_sha256"]
    for name, expected in json.loads(registration_bytes)["files"].items():
        assert sha256((args.replay.parent / name).read_bytes()).hexdigest() == expected
    assert replay["prime"] == primary["prime"] == 1009
    count = len(replay["checks"])
    assert 0 < count <= len(replay["schedule"])
    assert [row["candidate_id"] for row in replay["checks"]] == replay["schedule"][:count]
    assert replay["unverified_candidate_ids"] == replay["schedule"][count:]
    assert replay["complete_separate_implementation_replay"] == (count == len(replay["schedule"]))
    certificate = primary["certificate"]
    rank = certificate["rank"]
    minor = np.frombuffer(raw_block(args.results / "primary", certificate["minor"]), dtype="<u2").reshape(rank, rank)
    inverse = np.frombuffer(raw_block(args.results / "primary", certificate["inverse"]), dtype="<u2").reshape(rank, rank)
    assert np.all(minor < 1009) and np.all(inverse < 1009)
    selected = {row["candidate_id"]: (index, row) for index, row in enumerate(replay["checks"])}
    vectors = np.zeros((count, 1040), dtype=np.uint16)
    found = set()
    for batch in primary["batches"]:
        raw = raw_block(args.results / "primary", batch)
        assert len(raw) == 2080 * len(batch["candidate_ids"])
        for within_batch, candidate in enumerate(batch["candidate_ids"]):
            if candidate not in selected:
                continue
            index, check = selected[candidate]
            data = raw[2080 * within_batch:2080 * (within_batch + 1)]
            assert sha256(data).hexdigest() == check["native_vector_sha256"]
            assert check["all_coordinates_equal"] and check["complete_native_coordinates"] == 1040
            assert check["primary_position"] == certificate["candidate_positions"][index]
            assert check["scalar_values"] == batch["scalar_values"][within_batch]
            vectors[index] = np.frombuffer(data, dtype="<u2")
            found.add(candidate)
    assert found == set(selected)
    assert np.array_equal(vectors[:, certificate["functional_positions"]], minor[:count])
    product = minor[:count].astype(np.int64) @ inverse[:, :count].astype(np.int64) % 1009
    assert np.array_equal(product, np.eye(count, dtype=np.int64))
    report = {
        "schema": "f4-separately-replayed-native-prefix-duality-v1",
        "passed": True,
        "checker_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "primary_checkpoint_sha256": primary["checkpoint_sha256"],
        "replay_checkpoint_sha256": replay["checkpoint_sha256"],
        "native_independent_lower_bound": count,
        "full_primary_sampled_rank": rank,
        "full_native_543_acceptance_complete": count == rank == 543,
        "complete_native_coordinates_authenticated": count * 1040,
        "identity_product_entries_checked": count * count,
        "dual_matrix_shape": [rank, count],
        "dual_definition": "First N columns of the saved primary inverse, with the unchanged saved native coordinate functionals; N equals native_independent_lower_bound.",
        "minor_raw_sha256": certificate["minor"]["raw_sha256"],
        "inverse_raw_sha256": certificate["inverse"]["raw_sha256"],
        "maximum_integer_product_sum": rank * 1008 * 1008,
        "prime": 1009,
        "new_native_candidates_evaluated": 0,
        "elimination_calls": 0,
        "remaining_selected_recipe_ids": replay["unverified_candidate_ids"],
        "complete_terminal_basis": False,
        "complete_C04": False,
        "points_claimed": 0,
        "checker_CPU_seconds": process_time() - started,
        "checker_peak_RSS_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
        "proof": "The independently reconstructed N native polynomial rows have a verified right inverse over F_1009. Their integral native definitions imply independence over the rationals. Unreplayed selected rows are not needed for this N-row proof; the retained numerical inverse supplies actual linear functionals.",
    }
    args.out.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps(report, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
