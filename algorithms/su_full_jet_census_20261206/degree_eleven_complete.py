"""Recover the full three-colour degree-eleven character and enumerate every remaining charge shift."""
import argparse
from collections import Counter, defaultdict
import json
from math import comb
from pathlib import Path

from cochain_dimensions import colour_traces
from degree_ten_census import digest, read
from frontier import blocks
from polarized_cochains import polarized_column
from review_orbit_level import THEOREM_SHA256
from review_schur_census import coefficients
from schur_characters import branching, partitions


def calculate(repository, data):
    names = ("su3-degree11-all-rotations.json", "su3-degree11-extended-census.json",
             "su3-degree11-level24-rotations.json", "su3-degree11-pure.json",
             "su3-degree10-census.json", "su3-bmn-sources.json")
    full, base, previous, pure, ten, bmn = [read(data / name) for name in names]
    if (full["colours"] != 3 or full["degree"] != 11 or full["cutoff"] != 30
            or full["input_sha256"][names[1]] != digest(data / names[1])
            or {tuple(row["diagram"]) for row in ten["degree_ten"]["detected"]} != set(partitions(10))
            or ten["cartan_theorem_sha256"] != THEOREM_SHA256
            or digest(repository / "algorithms/perturbative_cartan_targets.md") != THEOREM_SHA256
            or bmn["colours"] != 3 or bmn["cutoff"] != 30
            or any(x["classical"] != x["gravitons"] + x["threshold"] for x in bmn["by_level"].values())):
        raise ValueError("The earlier Cartan and derivative-free certificates differ")
    shapes, table = coefficients(11, repository)
    recorded = base["detected"] + full["additional_diagrams"]
    pairs = {tuple(row["diagram"]): [row["negative"], row["positive"]] for row in recorded}
    if (len(pairs) != len(recorded) or set(shapes) != set(pairs)
            or len(shapes) != full["injective_diagrams"] or len(shapes) != full["total_diagrams"]):
        raise ArithmeticError("The signed characters lack a Cartan witness for at least one diagram")

    # Independent of the earlier inversion of the ordinary finite-charge table.
    colour = colour_traces(repository)
    from exact_dims import character
    for shape in shapes:
        virtual = Counter()
        for length in range(12):
            column = polarized_column(3, shape, length, colour, character)
            for parity, dimension in column.items():
                virtual[parity] += parity * (-1)**length * dimension
        if pairs[shape] != [virtual[-1], virtual[1]]:
            raise ArithmeticError(("The polarized chain index differs", shape))
    levels = defaultdict(Counter)
    for weight, multiplicities in table.items():
        degree = 2*sum(weight) + sum(weight[:2])
        strips = branching(weight)
        if multiplicities != [strips.get(shape, 0) for shape in shapes]:
            raise ArithmeticError("The two Taylor characters differ")
        values = [sum(m * pairs[shape][k] for shape, m in zip(shapes, multiplicities, strict=True))
                  for k in range(2)]
        levels[degree].update(charges=1, negative=values[0], positive=values[1])
    if len(table) != comb(15, 4) or sum(r["charges"] for r in levels.values()) != len(table):
        raise ArithmeticError("The five-coordinate charge inventory is incomplete")
    in_window = sum(x["negative"] + x["positive"] for j, x in levels.items() if j <= 30)
    if (in_window != full["degree_eleven_permanent_lower"] or
            any(j <= 30 and (full["by_level"][str(j)]["complete"] != r["charges"] or
                any(full["by_level"][str(j)][k] != r[k] for k in ("negative", "positive")))
                for j, r in levels.items())):
        raise ArithmeticError("The transported complete character differs inside the registered window")

    charges = {tuple(row[2:7]) for row in blocks(3, 30) if row[-2:] == (0, 1)}
    pure_counts = Counter(2 * sum(w) for w in charges if w[:2] == (0, 0))
    if pure_counts != {int(j): row["ordinary_charges"] for j, row in bmn["by_level"].items()}:
        raise ArithmeticError("The derivative-free source census misses a registered charge")
    reasons = defaultdict(Counter)
    remaining_second = defaultdict(list)
    for w in sorted(charges):
        j = 2*sum(w) + sum(w[:2])
        for r in range(1, min(w[2:])+1):
            target = (w[0]+r, w[1]+r, *(i-r for i in w[2:]))
            if target not in charges or sum(target) != sum(w)-r or 2*sum(target)+sum(target[:2]) != j:
                raise ArithmeticError("A proposed shift leaves the registered physical level")
            if w[:2] == (0, 0):
                reason = "closed_derivative_free_source"
            elif sum(target) <= 11:
                reason = "injective_target"
            else:
                reason = "outside_these_two_exclusions"
                if r == 2:
                    remaining_second[j].append([w, target])
            reasons[j, r][reason] += 1

    # Subtract the mandatory r theta slots of each flavour. The residual
    # two dotted and three theta charges have physical costs three and two.
    for j in range(31):
        for r in range(1, j//6+1):
            total = sum((dots+1) * comb((j-6*r-3*dots)//2+2, 2)
                        for dots in range((j-6*r)//3+1) if (j-6*r-3*dots) % 2 == 0)
            if total != reasons[j, r].total():
                raise ArithmeticError(("Independent charge count differs", j, r))
    last = {}
    for r in range(1, 6):
        pending = [j for j in range(31) if reasons[j, r]["outside_these_two_exclusions"]]
        last[r] = min(pending)-1 if pending else 30
    # An uncovered target has degree at least twelve. Its source has at least
    # one dotted slot, hence level at least 2*(12+r)+1.
    if last != {r: min(30, 2 * (12+r)) for r in range(1, 6)}:
        raise ArithmeticError("The all-orders exclusions or their endpoints differ")
    if any(sum(w) != 14 or sum(t) != 12 for arrows in remaining_second.values() for w, t in arrows):
        raise ArithmeticError("An additional second-order Taylor degree remains")
    return dict(colours=3, degree=11, diagrams=len(shapes),
                input_sha256={name: digest(data / name) for name in names},
                cartan_theorem_sha256=ten["cartan_theorem_sha256"],
                by_level=dict(sorted(levels.items())), permanent_all_levels=sum(x["negative"]+x["positive"] for x in levels.values()),
                permanent_through_30=in_window, increase_over_46_diagrams=in_window-previous["degree_eleven_permanent_lower"],
                increase_beyond_two_pure_diagrams=in_window-pure["degree_eleven_permanent_through_30"],
                registered_full_window_lower=full["full_window_permanent_lower"],
                charge_shifts=[dict(level=j, order=r, **counts) for (j,r),counts in sorted(reasons.items()) if counts],
                vanishing_through_level=last, remaining_second_order_by_charge=dict(sorted(remaining_second.items())))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", required=True, type=Path)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(), args.data)
    raw = (json.dumps(result, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The full degree-eleven and perturbative receipt differs")
    print(result["diagrams"], result["permanent_through_30"], result["vanishing_through_level"])
