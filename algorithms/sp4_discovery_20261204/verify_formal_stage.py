#!/usr/bin/env python3
"""Independent literal full formal complex check, optionally checkpointed."""
from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import sys
import time

from flint import nmod_mat

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native
from sp3_verify import canonical_literal, decode_rows, load, q_literal, raising_literal
from stream_packet import load_formal_packet


def check_complete_minor(rows, proof, prime):
    """Recontract every entry of the supplied full lower-bound minor.

    Nilpotence and the sum of the two certified minor orders give the upper
    bounds.  Finding pivots again in a much larger rectangular matrix is
    unnecessary and had caused the retained first attempt to exit137.
    """
    words = sorted({word for row in rows for word in row})
    word_ids = {word: i for i, word in enumerate(words)}
    parent = list(range(len(rows)))
    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    first = {}
    for i, row in enumerate(rows):
        for word in row:
            if word in first:
                left, right = root(i), root(first[word])
                if left != right:
                    parent[left] = right
            else:
                first[word] = i
    groups = defaultdict(list)
    for i, row in enumerate(rows):
        if row:
            groups[root(i)].append(i)
    groups = sorted(groups.values(), key=lambda group: group[0])
    assert len(groups) == len(proof["components"])
    assert len(set(proof["rows"])) == len(set(proof["columns"])) == proof["rank"]
    offset, determinant, entries = 0, 1, 0
    for source, component in zip(groups, proof["components"]):
        columns = {word_ids[word] for i in source for word in rows[i]}
        assert component["rows"] == len(source) and component["columns"] == len(columns)
        order = component["rank"]
        selected_rows = proof["rows"][offset:offset + order]
        selected_columns = proof["columns"][offset:offset + order]
        assert set(selected_rows).issubset(source) and set(selected_columns).issubset(columns)
        selected_words = [words[i] for i in selected_columns]
        for i in selected_rows:
            assert all(getattr(value, "denominator", 1) == 1 for value in rows[i].values())
        minor = nmod_mat([[int(rows[i].get(word, 0)) for word in selected_words]
                          for i in selected_rows], prime)
        got = int(minor.det()) if order else 1
        assert got and got == component["determinant"]
        determinant = determinant * got % prime
        entries += order * order
        offset += order
    assert offset == proof["rank"] and determinant == proof["determinant"]
    return {"rank": offset, "determinant": determinant, "minor_entries": entries,
            "complete_support_components": len(groups)}


def check(formal, incoming, outgoing, weight, stable, workdir, checkpoints=None):
    workdir = Path(workdir)
    pins = {name: native.sha256(workdir / name)
            for name in ("formal_complex.json.gz", "stable_certificate.json")}
    dependencies = native.source_inputs() + [
        {"path": str(Path(__file__).relative_to(ROOT)), "sha256": native.sha256(__file__)},
        {"path": "algorithms/native_solver_20261204/sp3_verify.py",
         "sha256": native.sha256(ROOT / "algorithms/native_solver_20261204/sp3_verify.py")},
        {"path": "algorithms/sp4_discovery_20261204/stream_packet.py",
         "sha256": native.sha256(Path(__file__).with_name("stream_packet.py"))},
    ]
    digest = hashlib.sha256(json.dumps({"inputs": pins, "weight": weight,
        "dependencies": dependencies}, sort_keys=True).encode()).hexdigest()
    destination = Path(checkpoints) / ("formal-" + digest + ".json") if checkpoints else None
    if destination and destination.exists():
        result = load(destination)
        assert result["passed"] and result["input_sha256"] == digest
        print(json.dumps({"stage": "reuse_independent_formal_check", **result}), flush=True)
        return result
    start = time.monotonic_ns()
    assert sorted(formal) == [10, 11, 12]
    assert len(incoming) == len(formal[10]) and len(outgoing) == len(formal[11])
    words = 0
    for length, rows in formal.items():
        for row in rows:
            assert row
            for word in row:
                assert canonical_literal(word) == (1, word)
                assert sum(map(len, word)) == length
                actual = [0] * 5
                for trace in word:
                    for a, b, theta in trace:
                        assert a >= 0 and b >= 0 and a + b + len(theta) > 0
                        assert tuple(sorted(set(theta))) == theta
                        actual[0] += a
                        actual[1] += b
                        for flavour in theta:
                            assert flavour in (0, 1, 2)
                            actual[2 + flavour] += 1
                assert actual == weight
                words += 1
            assert all(not raising_literal(row, i) for i in (1, 2, 3))
        assert sum(native.dimensions(tuple(weight), length, 6).values()) == len(rows)
        independence, _, _ = native.formal_rank(rows, 1000003)
        assert independence["rank"] == len(rows)
        print(json.dumps({"stage": "independent_formal_basis", "length": length,
                          "dimension": len(rows), "cumulative_words": words}), flush=True)
    for length, sources, images in ((10, formal[10], incoming), (11, formal[11], outgoing)):
        for source, image in zip(sources, images):
            assert q_literal(source) == image
            assert not q_literal(image)
        print(json.dumps({"stage": "independent_literal_Q0_and_nilpotence", "length": length,
                          "inputs": len(sources)}), flush=True)
    rin = check_complete_minor(incoming, stable["incoming"], 1000003)
    rout = check_complete_minor(outgoing, stable["outgoing"], 1000003)
    assert rin["rank"] == stable["incoming"]["rank"]
    assert rout["rank"] == stable["outgoing"]["rank"]
    assert rin["rank"] + rout["rank"] == len(formal[11])
    assert all(native.sha256(workdir / name) == value for name, value in pins.items())
    result = {"passed": True, "input_sha256": digest, "highest_weight_word_checks": words,
              "incoming_rank": rin["rank"], "outgoing_rank": rout["rank"],
              "literal_Q0_inputs": len(incoming) + len(outgoing),
              "literal_nilpotence_inputs": len(incoming) + len(outgoing),
              "full_incoming_minor": rin, "full_outgoing_minor": rout,
              "full_stable_cohomology_dimension": 0, "input_files": pins,
              "verification_dependencies": dependencies, "wall_ns": time.monotonic_ns() - start}
    if destination:
        destination.parent.mkdir(parents=True, exist_ok=True)
        temporary = destination.with_suffix(".partial")
        native.save_json(temporary, result)
        temporary.replace(destination)
    print(json.dumps({"stage": "complete_independent_formal_check", **result}), flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--checkpoints", type=Path)
    args = parser.parse_args()
    formal, incoming, outgoing = load_formal_packet(args.workdir)
    check(formal, incoming, outgoing, [3, 3, 7, 0, 0],
          load(args.workdir / "stable_certificate.json"), args.workdir, args.checkpoints)
