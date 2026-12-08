"""Bound formal survivors from the full finite cochain indices at SU(3) levels 25 and 26."""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

from cochain_dimensions import colour_traces
from degree_ten_census import digest, read
from frontier import blocks
from orbit_level import dimensions
from polarized_cochains import polarized_column
from review_schur_census import coefficients
from schur_characters import branching
from schur_survivors import parity_index


def calculate(repository, data):
    names = ("su3-degree11-complete.json", "su3-degree11-all-rotations.json",
             "su3-narrow-ward.json", "su3-bmn-taylor.json", "su3-taylor-hooks.json",
             "su3-full-window-hooks.json", "su3-cochains.csv.gz")
    pins = {name: digest(data / name) for name in names}
    complete, rotations, narrow, bmn, hooks, extra = [read(data / name) for name in names[:-1]]
    if (complete["input_sha256"][names[1]] != pins[names[1]]
            or rotations["input_sha256"][names[2]] != pins[names[2]]
            or rotations["input_sha256"][names[5]] != pins[names[5]]
            or rotations["input_sha256"][names[6]] != pins[names[6]]
            or narrow["input_sha256"][names[3]] != pins[names[3]]
            or extra["input_sha256"][names[4]] != pins[names[4]]
            or complete["registered_full_window_lower"] != rotations["full_window_permanent_lower"]
            or set(complete["vanishing_through_level"]) != set(map(str, range(1, 6)))
            or min(complete["vanishing_through_level"].values()) < 26):
        raise ValueError("The three-colour page exclusions or the preceding counts differ")

    shapes, table = coefficients(12, repository)
    colour = colour_traces(repository)
    from exact_dims import character
    indices = {}
    for shape in shapes:
        signed = Counter()
        for length in range(13):
            dims = polarized_column(3, shape, length, colour, character)
            for parity in (-1, 1):
                signed[parity] += parity * (-1)**length * dims[parity]
        indices[shape] = signed

    hook_counts = {}
    for row in hooks["hooks"] + extra["new_diagrams"]:
        if row["degree"] == 12:
            width = row["first_row"]
            shape = (width,) + (1,) * (12-width)
            if width <= 3 or shape in hook_counts:
                raise ValueError("The prior wide hooks overlap")
            hook_counts[shape] = sum(s[-2] for s in row["sectors"])
    closed = {tuple(w): h for w, h, _ in bmn["ordinary"] if sum(w) == 12}
    levels = {}
    for level in (25, 26):
        ordinary = dimensions(data, 3, level)
        registered = {row[2:7] for row in blocks(3, level) if row[1] == level and row[-2:] == (0, 1)}
        if set(ordinary) != registered:
            raise ValueError("A registered charge is absent from the finite cochain table")
        sectors = defaultdict(Counter)
        wider_multiplicities = Counter()
        for w, rows in ordinary.items():
            q = sum(w)
            raw = parity_index(rows, q)
            sector = sectors[q]
            sector.update(charges=1, negative_index_bound=abs(raw[0]), positive_index_bound=abs(raw[1]))
            if q != 12:
                continue
            strips = branching(w)
            if table[w] != [strips.get(s, 0) for s in shapes]:
                raise ArithmeticError("The two Taylor branching calculations differ")
            by_parity = [sum(m * indices[s][p] for s, m in strips.items()) for p in (-1, 1)]
            if raw != by_parity:
                raise ArithmeticError(("The polarized and ordinary finite cochain indices differ", w))
            counts = Counter()
            for s, multiplicity in strips.items():
                bound = sum(abs(value) for value in indices[s].values())
                if s[0] <= 3:
                    counts["narrow"] += multiplicity * bound
                elif s[1:] == (1,) * (len(s)-1):
                    if bound != hook_counts[s]:
                        raise ArithmeticError("The native hook cohomology differs from its index")
                    counts["wide_hooks"] += multiplicity * bound
                else:
                    wider_multiplicities[s] += multiplicity
                    counts["additional"] += multiplicity * bound
            if counts["narrow"] != closed[w] or counts.total() < sum(map(abs, raw)):
                raise ArithmeticError("Inconsistent narrow cohomology or triangle bound")
            sector.update(counts)
        if sectors[12]["narrow"] != narrow["degrees"]["12"]["closed_by_level"][str(level)]:
            raise ArithmeticError("The previous narrow contribution differs")
        lower = sum(c["negative_index_bound"] + c["positive_index_bound"] for c in sectors.values())
        refined = sum(sectors[12][k] for k in ("narrow", "wide_hooks", "additional"))
        lower += refined - sectors[12]["negative_index_bound"] - sectors[12]["positive_index_bound"]
        levels[level] = dict(charges=len(ordinary), by_degree=dict(sorted(sectors.items())),
                             additional_diagrams=[dict(diagram=s, weight_multiplicity=m,
                                 signed_indices=[indices[s][-1], indices[s][1]])
                                 for s, m in sorted(wider_multiplicities.items())],
                             permanent_lower=lower)
    gain = sum(row["by_degree"][12]["additional"] for row in levels.values())
    return dict(colours=3, cutoff=30, input_sha256=pins, levels=levels,
                previous_full_window_lower=complete["registered_full_window_lower"],
                additional_permanent_lower=gain,
                full_window_permanent_lower=complete["registered_full_window_lower"]+gain)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(), args.data)
    payload = (json.dumps(result, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(payload)
    elif args.verify.read_bytes() != payload:
        raise ArithmeticError("The formal level-25/26 index certificate differs")
    print(result["additional_permanent_lower"], result["full_window_permanent_lower"])
