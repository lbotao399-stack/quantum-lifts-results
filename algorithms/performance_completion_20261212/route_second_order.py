"""Rank archived full-charge candidates by complete cochain size; run no solver."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "algorithms/su_full_jet_census_20261206/data"
INPUTS = (
    "su3-cochains.csv.gz",
    "su3-degree11-complete.json",
    "su3-taylor-page-indices.json",
    "su3-graviton-page-bounds.json",
    "su3-two-degree14-rotations-charges.json",
)


def read(name):
    return json.loads((DATA / name).read_bytes())


def canonical(weight):
    return tuple(sorted(weight[:2], reverse=True) + sorted(weight[2:], reverse=True))


def calculate():
    raw = read("su3-degree11-complete.json")["remaining_second_order_by_charge"]
    assert {k: len(v) for k, v in raw.items()} == {"29": 72, "30": 84}
    orbit_counts = Counter()
    raw_pairs = []
    for level, pairs in raw.items():
        for source, target in pairs:
            source, target = tuple(source), tuple(target)
            assert target == tuple(a + b for a, b in zip(source, (2, 2, -2, -2, -2)))
            assert 2 * sum(source) + sum(source[:2]) == int(level)
            assert 2 * sum(target) + sum(target[:2]) == int(level)
            orbit_counts[canonical(source)] += 1
            raw_pairs.append((source, target))
    assert len(orbit_counts) == 22

    arrows = [
        (tuple(source), tuple(target))
        for source, target in read("su3-taylor-page-indices.json")["possible_arrows"]
        if target[0] - source[0] == 2
    ]
    assert len(arrows) == 21
    absent = sorted(set(orbit_counts) - {source for source, _ in arrows})
    assert absent == [(1, 0, 9, 2, 2)]
    exclusions = {
        (tuple(row["source"]), tuple(row["target"]))
        for row in read("su3-graviton-page-bounds.json")["excluded_arrows"]
    }
    assert len(exclusions) == 3 and exclusions <= set(arrows)

    required = set()
    for source, target in raw_pairs:
        required.update((source, target, tuple((a + b) // 2 for a, b in zip(source, target))))
    dimensions = defaultdict(Counter)
    with gzip.open(DATA / "su3-cochains.csv.gz", "rt") as handle:
        for row in csv.DictReader(handle):
            weight = tuple(int(row[key]) for key in ("n_plus", "n_minus", "theta_1", "theta_2", "theta_3"))
            if weight not in required:
                continue
            assert int(row["N"]) == 3
            length, parity = int(row["Y"]), int(row["C"])
            assert parity in (-1, 1)
            for kind in ("finite", "stable"):
                dimensions[weight][length, parity, kind] += int(row[kind])
    for weight in required:
        assert dimensions[weight] == dimensions[canonical(weight)]

    def sector(weight):
        rows = []
        for length in range(sum(weight) + 1):
            row = {"length": length}
            for kind in ("finite", "stable"):
                row[kind] = {
                    "negative": dimensions[weight][length, -1, kind],
                    "positive": dimensions[weight][length, 1, kind],
                }
                row[kind]["total"] = sum(row[kind].values())
            rows.append(row)
        return {
            "weight": weight,
            "lengths": rows,
            "totals": {kind: sum(row[kind]["total"] for row in rows) for kind in ("finite", "stable")},
        }

    exact_charges = {
        tuple(row[0]): {"classical_dimension": row[1], "final_dimension_certified": row[2]}
        for row in read("su3-two-degree14-rotations-charges.json")["exact_ordinary_charges"]
    }
    ranked = []
    for source, target in arrows:
        middle = tuple((a + b) // 2 for a, b in zip(source, target))
        sectors = [sector(weight) for weight in (source, middle, target)]
        ranked.append({
            "source": source,
            "first_correction_charge": middle,
            "target": target,
            "level": 2 * sum(source) + sum(source[:2]),
            "finite_dimensions": [item["totals"]["finite"] for item in sectors],
            "stable_trace_dimensions": [item["totals"]["stable"] for item in sectors],
            "complete_finite_chain_size": sum(item["totals"]["finite"] for item in sectors),
            "excluded_by_Cartan_certificate": (source, target) in exclusions,
            "raw_charge_orbit_size": orbit_counts[source],
        })
    ranked.sort(key=lambda row: (row["complete_finite_chain_size"], row["source"]))
    eligible = [row for row in ranked if not row["excluded_by_Cartan_certificate"]]
    assert len(eligible) == 18
    selected = eligible[0]
    assert selected["source"] == (1, 0, 7, 4, 2)
    assert selected["finite_dimensions"] == [245809, 894075, 373935]
    assert selected["stable_trace_dimensions"] == [4484037, 9581670, 2411616]
    selected_sectors = [sector(selected[key]) for key in ("source", "first_correction_charge", "target")]
    for item in selected_sectors:
        item["existing_exact_charge_certificate"] = exact_charges.get(item["weight"])
        assert item["existing_exact_charge_certificate"] is None
    # A predecessor of the source or successor of the target would have a negative charge.
    predecessor = tuple(a - b for a, b in zip(selected["source"], (1, 1, -1, -1, -1)))
    successor = tuple(a + b for a, b in zip(selected["target"], (1, 1, -1, -1, -1)))
    assert min(predecessor) < 0 and min(successor) < 0

    return {
        "scope": "Read-only routing from archived characters and certified exclusions; no new cohomology calculation.",
        "selection_rule": "Minimum sum of all finite-colour cochains in the full source, middle and target ordinary charges, both conjugation parities and every letter length.",
        "weight_order": ["n_plus", "n_minus", "theta_1", "theta_2", "theta_3"],
        "raw_level_counts": {k: len(v) for k, v in raw.items()},
        "raw_source_charge_orbits": len(orbit_counts),
        "not_present_in_later_Taylor_arrow_inventory": absent,
        "later_second_order_arrows": len(arrows),
        "Cartan_excluded_arrows": len(exclusions),
        "remaining_rotation_arrows": len(eligible),
        "ordered_candidates": ranked,
        "selected": selected,
        "selected_full_cochains": selected_sectors,
        "negative_charge_predecessor": predecessor,
        "negative_charge_successor": successor,
        "full_chain_has_exactly_three_nonnegative_charges": True,
        "positive_second_differential_established": False,
        "classical_source_page_established": False,
        "first_page_survival_established": False,
        "solver_executed": False,
        "projection_construction_executed": False,
        "new_timing_experiment": False,
        "new_score_points_awarded": 0,
        "input_sha256": {name: sha256((DATA / name).read_bytes()).hexdigest() for name in INPUTS},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = calculate()
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({
        "source": result["selected"]["source"],
        "target": result["selected"]["target"],
        "complete_finite_chain_size": result["selected"]["complete_finite_chain_size"],
        "positive_second_differential_established": False,
        "solver_executed": False,
        "new_score_points_awarded": 0,
    }))
