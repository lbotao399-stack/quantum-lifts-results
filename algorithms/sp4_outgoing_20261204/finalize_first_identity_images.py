#!/usr/bin/env python3
"""Authenticate and independently finish the achieved 58-image certificate.

The immutable coefficient replay remains unchanged. Its earlier `complete`
field referred to the unused goal of saturating all 63 terminal identities.
This receipt certifies exactly the achieved 58-dimensional image lower bound.
It never constructs the full nested JSON source/image object in memory.
"""
import argparse
import gzip
import json
from pathlib import Path
import pickle
import resource
import time

import verify_first_identity_images as replay


def metadata(text, key):
    marker = json.dumps(key) + ":"
    start = text.index(marker) + len(marker)
    return json.JSONDecoder().raw_decode(text, start)[0]


def compare_rows(text, key, rows):
    marker = json.dumps(key) + ":["
    cursor = text.index(marker) + len(marker)
    for index, row in enumerate(rows):
        expected = json.dumps(replay.native.export_rows([row])[0], separators=(",", ":"))
        assert text[cursor:cursor + len(expected)] == expected, (key, index)
        cursor += len(expected)
        if index + 1 < len(rows):
            assert text[cursor] == ","
            cursor += 1
    assert text[cursor] == "]"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU, (180, 181))
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024**3, 2 * 1024**3))
    started = time.process_time_ns()
    replay_path = args.work / "independent-identity-images.json"
    replay_receipt = json.loads(replay_path.read_text())
    checkpoint = args.work / "first-target-identity-images.pkl.gz"
    with gzip.open(checkpoint, "rb") as stream:
        state = pickle.load(stream)
    source_path = args.work / "first-target-identity-images.json.gz"
    text = gzip.decompress(source_path.read_bytes()).decode()
    assert replay_receipt["pins"]["checker"] == replay.digest(replay.__file__)
    assert replay_receipt["pins"]["native"] == replay.digest(replay.native.__file__)
    assert replay_receipt["pins"]["literal"] == replay.digest(replay.literal.__file__)
    assert replay_receipt["pins"]["rational_projector"] == replay.digest(replay.rational.__file__)
    assert state["pins"] == replay_receipt["production_pins"] == metadata(text, "pins")
    for name, claimed in state["pins"].items():
        assert replay.digest(replay.ROOT / name) == claimed
    assert len(state["sources"]) == len(state["images"]) == len(state["recipes"]) == len(replay_receipt["rows"]) == 58
    assert metadata(text, "recipes") == state["recipes"]
    assert metadata(text, "prime") == replay.PRIME
    assert metadata(text, "image_rank_lower_bound") == 58
    assert metadata(text, "terminal_identity_dimension") == 63
    for index, row in enumerate(replay_receipt["rows"]):
        assert row["index"] == index and row["all_coefficients_match"]
        assert row["recipe"] == state["recipes"][index]
        assert row["source_sha256"] == replay.row_digest(state["sources"][index])
        assert row["image_sha256"] == replay.row_digest(state["images"][index])
    compare_rows(text, "sources", state["sources"])
    compare_rows(text, "images", state["images"])
    columns = [replay.native.decoded(word) for word in metadata(text, "native_coordinate_words")]
    assert len(columns) == len(set(columns)) == 58
    determinant = replay.determinant([[row.get(word, 0) for word in columns] for row in state["images"]])
    assert determinant == metadata(text, "determinant") == 363477
    result = {"schema": "independent-sp4-first-achieved-identity-image-rank-v1", "complete": True,
              "checker_sha256": replay.digest(__file__), "coefficient_replay_sha256": replay.digest(replay_path),
              "coefficient_replay_code_sha256": replay.digest(replay.__file__),
              "checkpoint_sha256": replay.digest(checkpoint), "portable_certificate_sha256": replay.digest(source_path),
              "production_pins": state["pins"], "prime": replay.PRIME,
              "independently_replayed_source_rows": 58, "independently_replayed_image_rows": 58,
              "all_portable_polynomial_coefficients_authenticated": True,
              "image_rank_lower_bound": 58, "minor_determinant": determinant,
              "determinant_method": "Separate standard-library modular Gaussian elimination",
              "terminal_identity_dimension": 63, "terminal_surjectivity_claim": False,
              "finite_cohomology_claim": False,
              "cpu_seconds": (time.process_time_ns() - started) / 1e9,
              "max_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    replay.save(args.output, result)
    print(json.dumps({key: result[key] for key in ("complete", "image_rank_lower_bound", "minor_determinant", "cpu_seconds", "max_rss_kib")}), flush=True)


if __name__ == "__main__":
    main()
