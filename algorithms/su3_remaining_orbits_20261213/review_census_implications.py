"""Independent positive strip recurrence and full ordinary-charge audit."""
from collections import Counter, defaultdict
import csv
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = ROOT / "algorithms/su_full_jet_census_20261206/data"


@cache
def partitions(n, upper=None):
    if not n:
        return ((),)
    return tuple((first,) + rest for first in range(min(n, n if upper is None else upper), 0, -1)
                 for rest in partitions(n - first, first))


@cache
def vertical(shape, boxes):
    old = shape + (0,) * boxes
    return tuple(p for p in partitions(sum(shape) + boxes)
                 if all(0 <= (p[i] if i < len(p) else 0) - (old[i] if i < len(old) else 0) <= 1
                        for i in range(max(len(p), len(old)))))


@cache
def coefficients(weight):
    a, b, c, d, e = weight
    # h_a h_b has one copy of every two-row diagram (a+b-j,j).
    values = Counter({tuple(x for x in (a + b - j, j) if x): 1
                      for j in range(min(a, b) + 1)})
    for odd in (c, d, e):
        after = Counter()
        for shape, value in values.items():
            for candidate in vertical(shape, odd):
                after[candidate] += value
        values = after
    return values


def read(name):
    return json.loads((DATA / name).read_bytes())


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (120, 125))
    resource.setrlimit(resource.RLIMIT_AS, (3 * 1024**3,) * 2)
    packet_path = HERE / "census_implications_20261213.json"
    packet = json.loads(packet_path.read_bytes())
    old = read("su3-two-degree14-rotations-charges.json")
    old_rows = {tuple(w): (n, permanent) for w, n, permanent in old["exact_ordinary_charges"]}
    known = {p for q in range(12, 16) for p in partitions(q) if p[0] <= 3}
    for filename, field in (("su3-taylor-hooks.json", "hooks"),
                            ("su3-full-window-hooks.json", "new_diagrams")):
        for row in read(filename)[field]:
            if row["degree"] >= 12:
                known.add((row["first_row"],) + (1,) * (row["degree"] - row["first_row"]))
    for filename, field in (("su3-degree12-exact-charges.json", "known_diagrams"),
                            ("su3-level26-nine-edges.json", "additional_diagrams"),
                            ("su3-two-degree14-rotations-lengths.json", "diagrams")):
        known.update(tuple(row["diagram"]) for row in read(filename)[field])
    added = {(7, 5): 8, (6, 6): 3, (6, 5, 1): 28}
    assert not known.intersection(added)
    complete = known.union(added)
    grid = {(a, b, c, d, e) for a in range(11) for b in range(11 - a)
            for c in range(16) for d in range(16 - c) for e in range(16 - c - d)
            if 3 * (a + b) + 2 * (c + d + e) <= 30}
    assert len(grid) == 7364
    inventory = defaultdict(dict)
    with gzip.open(DATA / "su3-cochains.csv.gz", "rt") as stream:
        for row in csv.DictReader(stream):
            weight = tuple(int(row[k]) for k in ("n_plus", "n_minus", "theta_1", "theta_2", "theta_3"))
            key = int(row["Y"]), int(row["C"])
            assert weight in grid and int(row["N"]) == 3
            assert int(row["j"]) == 3 * sum(weight[:2]) + 2 * sum(weight[2:])
            assert key not in inventory[weight]
            inventory[weight][key] = int(row["finite"])
    assert inventory.keys() == grid
    excess = {tuple(row["diagram"]): row["excess"]
              for row in read("su3-two-degree14-rotations-charges-review.json")["derivative_free_excess"]}
    reproduced, unresolved, missing_union = {}, {}, defaultdict(set)
    module_levels = {p: Counter() for p in added}
    for weight in sorted(grid):
        degree = sum(weight)
        assert inventory[weight].keys() == {(y, parity) for y in range(degree + 1) for parity in (-1, 1)}
        label = tuple(sorted(weight[:2], reverse=True)) + tuple(sorted(weight[2:], reverse=True))
        types = coefficients(label) if degree >= 12 else Counter()
        level = 2 * degree + sum(weight[:2])
        for shape, count in added.items():
            module_levels[shape][level] += count * types[shape]
        previous_complete = not set(types).difference(known)
        assert previous_complete == (weight in old_rows)
        if previous_complete:
            value = sum(parity * (-1) ** y * n for (y, parity), n in inventory[weight].items())
            value += sum(types[shape] * n for shape, n in excess.items())
            assert value == old_rows[weight][0]
            reproduced[weight] = value
        missing = set(types).difference(complete)
        if missing:
            unresolved[weight] = sorted(missing)
            missing_union[degree].update(missing)
        else:
            assert previous_complete, (weight, "new complete charge absent from claimed audit")
    assert len(reproduced) == 6014 and sum(reproduced.values()) == 4171675
    assert len(unresolved) == 1350
    assert {int(q): sorted(shapes) for q, shapes in missing_union.items()} == {
        int(q): [tuple(p) for p in shapes] for q, shapes in packet["remaining_classical_diagrams_by_degree"].items()}
    assert {tuple(row["weight"]): [tuple(p) for p in row["unclassified_diagrams"]]
            for row in packet["remaining_classical_charges"]} == unresolved
    dimension = json.loads((HERE / "dimension_receipt.json").read_bytes())
    for row in dimension["diagrams"]:
        indices = [sum((-1) ** x["length"] * x[key] for x in row["cochains"])
                   for key in ("negative", "positive")]
        assert sum(map(abs, indices)) == added[tuple(row["diagram"])]
    assert sum(added.values()) == 39
    for row in packet["new_permanent_modules"]:
        shape = tuple(row["diagram"])
        values = {k: v for k, v in module_levels[shape].items() if v}
        assert values == {int(k): v for k, v in row["complete_module_dimensions_by_physical_level"].items()}
    result = dict(schema="independent-su3-census-consequence-review-v1", passed=True,
                  implementation_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  reviewed_packet_sha256=sha256(packet_path.read_bytes()).hexdigest(),
                  complete_native_charge_grid=7364, recovered_complete_charges=6014,
                  recovered_complete_dimension=4171675, new_complete_charges=0,
                  unresolved_classical_charges=1350,
                  missing_diagram_counts={q: len(v) for q, v in sorted(missing_union.items())},
                  exact_diagram_multiplicities=[dict(diagram=p, total=n,
                      dimensions_by_physical_level={k: v for k, v in sorted(module_levels[p].items()) if v})
                      for p, n in added.items()],
                  scope="Independent positive strip recurrence and raw complete CSV checks; formal permanence proof reviewed in REVIEW_CENSUS_IMPLICATIONS.md. No claim of a larger complete census.",
                  score_change=0)
    path = HERE / "review_census_implications.json"
    assert not path.exists()
    path.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: result[k] for k in ("passed", "recovered_complete_charges", "new_complete_charges", "unresolved_classical_charges", "missing_diagram_counts")}))


if __name__ == "__main__":
    main()
