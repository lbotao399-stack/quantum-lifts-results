"""Exclude first-order images into the narrow degree-twelve and thirteen SU3 summands."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path

from balanced_bmn_cartan import digest
from bmn_sources import THRESHOLD_SHA256, highest_columns
from bmn_taylor_descendants import projected_multiplicity
from frontier import CUTOFFS, blocks
from reverse_taylor_bound import DEGREE, INPUTS
from schur_characters import branching, partitions, transpose


def highest_weight(shape):
    rows = shape + (0, 0)
    cols = transpose(shape) + (0, 0, 0)
    return (rows[0], rows[1], *(max(0, k-2) for k in cols[:3]))


def calculate(data, source):
    paths = [data / name for name in ("su3-degree12-restriction.json", "su3-taylor-hooks.json",
             "su3-bmn-taylor.json", "reverse-ward-nine.json", "reverse-ward-nine-native.json")]
    twelve, hooks, bmn, ward, native = (json.loads(p.read_bytes()) for p in paths)
    coefficient_hash = sha256(json.dumps(ward["coefficients"], separators=(",", ":")).encode()).hexdigest()
    if (ward["input_sha256"] != INPUTS or (ward["spin"], ward["flavour"], ward["degree"]) != (0, 1, DEGREE)
            or native["degree"] != DEGREE or native["coefficient_sha256"] != coefficient_hash
            or native["input_colours"] != list(range(8)) or native["equations"] <= 0
            or twelve["colours"] != 3 or twelve["cutoff"] != CUTOFFS[3]
            or any(twelve["input_sha256"][p.name] != digest(p) for p in paths[1:3])):
        raise ValueError("The Ward, Cartan or closed-completion inputs differ")

    columns = highest_columns(source, 3)
    charges = {w[2:7] for w in blocks(3, CUTOFFS[3]) if w[-2:] == (0, 1)}
    partner_checks, degree_rows = {}, {}
    for q in (12, 13):
        source_types = {highest_weight(s) for s in partitions(q+1) if len(s) < 3 or s[2] <= 3}
        pure = {transpose(v): rows for v, rows in columns.items() if sum(v) == q}
        for shape in sorted(pure):
            weight = highest_weight(shape)
            dots, tail = weight[:2], weight[2:]
            parent = tuple(k-1 for k in dots) + tuple(k+1 for k in tail)
            if parent in source_types:
                raise ArithmeticError("A narrow target has a polynomial first-order partner")
        partner_checks[q] = len(pure)
        counts_by_level = defaultdict(Counter)
        bound = 0
        for w in sorted(v for v in charges if sum(v) == q):
            level = 2*q + sum(w[:2])
            weights = branching(w)
            for v, rows in columns.items():
                if sum(v) != q:
                    continue
                m = projected_multiplicity(v, w)
                if m != weights.get(transpose(v), 0):
                    raise ArithmeticError("Ordinary weight and dotted-strip restriction disagree")
                for spin, row in enumerate(rows):
                    if row[4] != row[5]:
                        raise ArithmeticError("A derivative-free class lacks its closed product")
                    if m and row[4]:
                        y = q-spin
                        bound = max(bound, q+1-y+2)
                        counts_by_level[level][y] += m*row[4]
        if bound > DEGREE:
            raise ArithmeticError("The two-input Ward identity does not cover the complete length range")
        closed = {j: c.total() for j, c in sorted(counts_by_level.items())}
        if sum(closed.values()) != bmn["by_degree"][str(q)]["closed"]:
            raise ArithmeticError("The level counts differ from the full closed Taylor character")
        degree_rows[q] = dict(maximum_pair_degree=bound, closed_by_level=closed, closed=sum(closed.values()))

    # All higher incoming orders to q=13 inside level 30 start at zero dotted degree.
    for w in (v for v in charges if sum(v) == 13):
        for r in range(2, min(w[:2])+1):
            parent = (w[0]-r, w[1]-r, *(k+r for k in w[2:]))
            if parent[:2] != (0, 0) or sum(parent) != 15:
                raise ArithmeticError("A non-BMN higher-order parent remains at degree thirteen")
    source_census_path = data / "su3-bmn-sources.json"
    source_census = json.loads(source_census_path.read_bytes())
    if (bmn["bmn_sha256"] != digest(source_census_path) or source_census["upstream_git_blob"] != twelve["upstream_git_blob"]
            or source_census["threshold_sha256"] != THRESHOLD_SHA256):
        raise ValueError("The completed derivative-free level-30 source differs")
    remaining = []
    loss = Counter()
    for row in twelve["possible_incoming"]:
        orders = [item for item in row["possible_sources"] if item[0] > 1]
        if orders:
            remaining.append(dict(target=row["target"], lengths=row["lengths"],
                                  rotation_dimension=row["rotation_dimension"], possible_sources=orders))
            loss[24+sum(row["target"][:2])] += row["rotation_dimension"] * sum(row["lengths"].values())
    if {int(j):h for j,h in twelve["narrow_closed_by_level"].items()} != degree_rows[12]["closed_by_level"]:
        raise ArithmeticError("The degree-twelve native counts differ")
    lower_twelve = degree_rows[12]["closed"]-loss.total()
    old = hooks["incoming_bounds"]["13"]
    old_thirteen = old["previous_bmn_lower"]-old["previous_maximal_lower"]+old["maximal_classes"]+old["additional_bmn_lower"]
    total = twelve["full_window_permanent_lower"] + lower_twelve-twelve["narrow_permanent_lower"] + degree_rows[13]["closed"]-old_thirteen
    return dict(colours=3, cutoff=CUTOFFS[3], input_sha256={p.name:digest(p) for p in [*paths, source_census_path]},
                absent_first_order_partners=partner_checks, degrees=degree_rows, remaining_channels=remaining,
                possible_loss_by_level=dict(sorted(loss.items())), narrow_twelve_permanent_lower=lower_twelve,
                previous_narrow_thirteen_lower=old_thirteen, narrow_thirteen_permanent=degree_rows[13]["closed"],
                full_window_permanent_lower=total)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--source", type=Path, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = p.parse_args()
    result = calculate(args.data, args.source)
    raw = (json.dumps(result, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The narrow Taylor certificate differs")
    print(result["narrow_twelve_permanent_lower"], result["narrow_thirteen_permanent"], result["full_window_permanent_lower"])
