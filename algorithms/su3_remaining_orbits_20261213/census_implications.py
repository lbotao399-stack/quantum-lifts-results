#!/usr/bin/env python3
"""Exact coverage audit on the existing full SU(3)-through-30 inventory."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
import resource
import sys

PACKAGE = Path(__file__).resolve().parent
ROOT = PACKAGE.parents[1]
CENSUS = ROOT / "algorithms/su_full_jet_census_20261206"
DATA = CENSUS / "data"
sys.path.insert(0, str(CENSUS))
from review_rotation_page_indices import native_cochains, weights
from schur_characters import branching, partitions


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    registration_path = PACKAGE / "CENSUS_IMPLICATIONS_REGISTRATION.json"
    registration = json.loads(registration_path.read_bytes())
    resource.setrlimit(resource.RLIMIT_CPU, (120, 125))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3, 3 * 1024**3))
    for name, expected in registration["input_sha256"].items():
        assert digest(ROOT / name) == expected, name

    def read(name):
        return json.loads((DATA / name).read_bytes())

    old = read("su3-two-degree14-rotations-charges.json")
    old_review = read("su3-two-degree14-rotations-charges-review.json")
    assert old_review["packet_sha256"] == digest(DATA / "su3-two-degree14-rotations-charges.json")
    assert old["totals"] == old_review["totals"]
    for name, expected in old["input_sha256"].items():
        assert digest(DATA / name) == expected, name
    known = {shape for q in range(12, 16) for shape in partitions(q) if shape[0] <= 3}
    for filename, key in [("su3-taylor-hooks.json", "hooks"),
                          ("su3-full-window-hooks.json", "new_diagrams")]:
        for record in read(filename)[key]:
            degree, width = record["degree"], record["first_row"]
            if degree >= 12:
                known.add((width,) + (1,) * (degree - width))
    for filename, key in [("su3-degree12-exact-charges.json", "known_diagrams"),
                          ("su3-level26-nine-edges.json", "additional_diagrams"),
                          ("su3-two-degree14-rotations-lengths.json", "diagrams")]:
        known.update(tuple(record["diagram"]) for record in read(filename)[key])
    assert dict(Counter(map(sum, known))) == {int(q): count for q, count in old["diagrams_by_degree"].items()}

    dimension = json.loads((PACKAGE / "dimension_receipt.json").read_bytes())
    complete = json.loads((PACKAGE / "complete_two_prime_bounds_20261213.json").read_bytes())
    accepted = json.loads((PACKAGE / "review_five_orbit_acceptance.json").read_bytes())
    assert accepted["status"] == "accepted"
    assert complete["whole_target_Cartan_injective"] and complete["registered_two_prime_saturation_complete"]
    new_modules = []
    for row in dimension["diagrams"]:
        raw_indices = [sum((-1)**v["length"] * v[key] for v in row["cochains"])
                       for key in ["negative", "positive"]]
        total = sum(map(abs, raw_indices))
        new_modules.append({"diagram": row["diagram"], "conjugation_Euler_indices": raw_indices,
                            "exact_total_multiplicity": total,
                            "individual_length_multiplicities_claimed": False,
                            "incoming_all_orders_zero": True,
                            "outgoing_all_orders_zero": True,
                            "outgoing_reason": "Every positive-order target has degree at most eleven and the complete lower-degree Cartan kernel is zero."})
    assert sum(row["exact_total_multiplicity"] for row in new_modules) == sum(
        row["classical_dimension"] for row in complete["lengths"])
    new_shapes = {tuple(row["diagram"]) for row in new_modules}
    assert not known & new_shapes
    augmented = known | new_shapes
    lower_degree = read("su3-degree11-complete.json")
    assert lower_degree["degree"] == 11 and lower_degree["diagrams"] == 56
    assert lower_degree["cartan_theorem_sha256"] == "b107a66d00c105379771911fab6f8dea82a04398b2898ee5eadecebff4b08ecd"

    pages = read("su3-taylor-page-indices.json")
    all_edges = {tuple(map(tuple, pair)) for pair in pages["possible_arrows"]}
    first_edges = {pair for pair in all_edges if pair[1][0] - pair[0][0] == 1}
    second_edges = {pair for pair in all_edges if pair[1][0] - pair[0][0] == 2}
    assert len(first_edges) == 52 and len(second_edges) == 21 and len(all_edges) == 73
    old_cartan = {(tuple(row["source"]), tuple(row["target"]))
                  for row in read("su3-graviton-page-bounds.json")["excluded_arrows"]}
    route = json.loads((ROOT / "algorithms/su3_ward_full_chain_20261213/route_update.json").read_bytes())
    pr20 = {(tuple(row["source"]), tuple(row["target"])) for row in route["newly_zero"]}
    pr21_sources = {
        (1, 0, 6, 5, 2), (2, 0, 6, 4, 2), (2, 0, 5, 5, 2),
        (1, 0, 6, 4, 3), (1, 1, 6, 4, 2), (2, 0, 6, 3, 3),
        (1, 0, 5, 5, 3), (1, 1, 5, 5, 2), (1, 1, 6, 3, 3)}
    pr21 = {(source, tuple(x + y for x, y in zip(source, (2, 2, -2, -2, -2))))
            for source in pr21_sources}
    final_five = {(tuple(row["source"]), tuple(row["target"]))
                  for row in accepted["complete_second_page_orbits"]}
    groups = [old_cartan, pr20, pr21, final_five]
    assert [len(group) for group in groups] == [3, 4, 9, 5]
    assert set().union(*groups) == second_edges and sum(map(len, groups)) == 21

    first_packet = read("su3-first-order-taylor.json")
    assert first_packet["ward_input_slots"] == 12
    first_rows = {(tuple(row["source"]), tuple(row["target"])): row
                  for row in first_packet["arrows"] if row["rank_upper"]}
    assert set(first_rows) == first_edges
    newly_zero_first, remaining_first = [], []
    for edge, row in sorted(first_rows.items()):
        assert row["ward_partners"]
        assert all(sum(edge[0]) - length + 2 <= 12
                   for length, parity, bound in row["possible_by_length_and_parity"] if bound)
        remaining_pairs = [pair for pair in row["ward_partners"] if tuple(pair[1]) not in new_shapes]
        item = {"source": list(edge[0]), "target": list(edge[1]),
                "retained_Ward_partners": remaining_pairs}
        (remaining_first if remaining_pairs else newly_zero_first).append(item)
    length_zeros = {tuple(map(tuple, pair)) for pair in old["arrows_excluded_by_length_and_conjugation"]}
    incident = set()
    for row in remaining_first:
        edge = tuple(row["source"]), tuple(row["target"])
        if edge not in length_zeros:
            incident.update(weights(edge[0]))
            incident.update(weights(edge[1]))

    ordinary = native_cochains(DATA / "su3-cochains.csv.gz", 3, 30)
    assert len(ordinary) == 7364
    old_rows = {tuple(weight): (count, permanent) for weight, count, permanent in old["exact_ordinary_charges"]}
    excess = {tuple(row["diagram"]): row["excess"] for row in old_review["derivative_free_excess"]}
    new_excess = {tuple(row["diagram"]): row["exact_total_multiplicity"]
                  - (-row["conjugation_Euler_indices"][0] + row["conjugation_Euler_indices"][1])
                  for row in new_modules}
    assert all(value == 0 for value in new_excess.values())
    by_level = defaultdict(Counter)
    new_charges, remaining_charges = [], []
    remaining_diagrams = defaultdict(set)
    module_level_dimensions = {shape: Counter() for shape in new_shapes}
    old_recovered = set()
    for weight, finite in sorted(ordinary.items()):
        degree = sum(weight)
        level = 2 * degree + sum(weight[:2])
        types = branching(tuple(sorted(weight[:2], reverse=True)) + tuple(sorted(weight[2:], reverse=True))) if degree >= 12 else {}
        was_complete = types.keys() <= known
        if was_complete:
            assert weight in old_rows
            old_recovered.add(weight)
        else:
            assert weight not in old_rows
        signed = sum(parity * (-1)**length * amount for (length, parity), amount in finite.items())
        measured = signed + sum(types.get(shape, 0) * amount for shape, amount in excess.items())
        if was_complete:
            assert measured == old_rows[weight][0]
        for shape in new_shapes:
            module_level_dimensions[shape][level] += types.get(shape, 0)
        missing = types.keys() - augmented
        by_level[level]["charges"] += 1
        if missing:
            remaining_charges.append({"weight": weight, "level": level,
                                      "unclassified_diagrams": sorted(missing)})
            remaining_diagrams[degree].update(missing)
            by_level[level]["unresolved_classical_charges"] += 1
            continue
        permanent = weight not in incident
        by_level[level].update(exact_classical_charges=1, exact_classical_dimension=measured,
                               exact_final_charges=int(permanent),
                               exact_final_dimension=measured if permanent else 0)
        if not was_complete:
            new_charges.append({"weight": weight, "level": level, "classical_dimension": measured,
                                "permanent": permanent})
        else:
            assert not old_rows[weight][1] or permanent
    assert old_recovered == old_rows.keys()
    for row in new_modules:
        shape = tuple(row["diagram"])
        row["complete_module_dimensions_by_physical_level"] = {
            level: count * row["exact_total_multiplicity"]
            for level, count in sorted(module_level_dimensions[shape].items()) if count}
        row["global_lower_bound_increment_claimed"] = False
        row["proper_product_and_translation_ranks_claimed"] = False
    totals = sum(by_level.values(), Counter())
    result = {
        "schema": "su3-existing-census-consequence-v1",
        "registration_sha256": digest(registration_path),
        "colours": 3, "cutoff": 30,
        "new_permanent_modules": new_modules,
        "second_page": {"previous_possible_rotation_orbits": 21,
                        "disjoint_zero_batches": [3, 4, 9, 5],
                        "complete_rank_zero_through_level": 30, "remaining_orbits": []},
        "first_page": {"previous_possible_rotation_orbits": 52,
                       "newly_zero_complete_orbits": newly_zero_first,
                       "remaining_possible_orbits": remaining_first},
        "previous_totals": old["totals"], "totals": dict(totals),
        "levels": dict(sorted(by_level.items())),
        "new_complete_charges": new_charges,
        "remaining_classical_diagrams_by_degree": {q: sorted(shapes)
                                                    for q, shapes in sorted(remaining_diagrams.items())},
        "remaining_classical_charges": remaining_charges,
        "new_scoring_gate_claimed": False,
        "unresolved_scope": "All remaining charge blocks, all unsolved proper-product/translation ranks, SU4 and named other-group frontier targets remain required by the unchanged tests.",
        "score_change": 0,
    }
    assert not args.output.exists(), "Use a new output path; preserve audit receipts"
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"totals": dict(totals), "new_complete_charges": len(new_charges),
                      "remaining_diagrams_by_degree": {q: len(v) for q, v in remaining_diagrams.items()},
                      "new_first_zero_orbits": len(newly_zero_first),
                      "remaining_first_orbits": len(remaining_first)}))


if __name__ == "__main__":
    main()
