"""Bound surviving wide Taylor components at levels 27--30 by spin and the reverse Ward identity."""
import argparse
from collections import Counter
import json
from math import factorial
from pathlib import Path

from cochain_dimensions import colour_traces
from degree_ten_census import digest, read
from narrow_taylor_ward import highest_weight
from polarized_cochains import polarized_column
from review_cochain_dimensions import permutations_by_type
from review_schur_census import coefficients
from schur_characters import branching, partitions


def suffix_bound(dimensions, first):
    """Minimize cohomology at lengths >= first over every admissible adjacent rank."""
    selected = [int(y >= first) for y in range(len(dimensions))]
    remaining = dimensions.copy()
    last_edge = max(0, first-1)
    for y in reversed(range(last_edge, len(dimensions)-1)):
        paired = min(remaining[y], remaining[y+1])
        remaining[y] -= paired
        remaining[y+1] -= paired
    lower = sum(remaining[first:])

    # Vertex prices bound the dimension cancelled by every system of ranks.
    # The three-state recurrence checks that the displayed cancellation attains the bound.
    prices = range(3)
    costs = [u * dimensions[0] for u in prices]
    for y in range(1, len(dimensions)):
        price = selected[y-1]+selected[y]
        costs = [u * dimensions[y] + min(costs[v] for v in prices if u+v >= price) for u in prices]
    if sum(dimensions[first:])-min(costs) != lower:
        raise ArithmeticError("Adjacent ranks and vertex prices give different bounds")
    return lower


def calculate(repository, data):
    names = ("su3-levels25-26-indices.json", "su3-degree11-complete.json", "su3-narrow-ward.json",
             "reverse-ward-nine.json", "reverse-ward-nine-native.json")
    pins = {name: digest(data / name) for name in names}
    earlier, complete, narrow, ward, native = [read(data / name) for name in names]
    if (earlier["input_sha256"][names[1]] != pins[names[1]]
            or earlier["input_sha256"][names[2]] != pins[names[2]]
            or narrow["input_sha256"][names[3]] != pins[names[3]]
            or narrow["input_sha256"][names[4]] != pins[names[4]]
            or native["degree"] != ward["degree"] or ward["degree"] != 9
            or native["input_colours"] != list(range(8))
            or complete["vanishing_through_level"]["2"] < 28
            or any(complete["vanishing_through_level"][str(r)] < 30 for r in (3, 4, 5))):
        raise ValueError("The Ward range or earlier page bounds differ")

    shapes, table = coefficients(12, repository)
    source_types = {highest_weight(s) for s in partitions(13) if len(s) < 3 or s[2] <= 3}
    colour = colour_traces(repository)
    from exact_dims import character
    records = {}
    first = 13+2-ward["degree"]
    for shape in shapes:
        if shape[0] <= 3 or len(shape) == 1 or shape[1] == 1:
            continue
        w = highest_weight(shape)
        partner = (w[0]-1, w[1]-1, *(i+1 for i in w[2:]))
        absent = partner not in source_types
        if absent != (shape[1] <= 3):
            raise ArithmeticError(("The shifted polynomial partner test differs", shape))
        rows = [polarized_column(3, shape, y, colour, character) for y in range(13)]
        bounds = {}
        for start in (0, first):
            bounds[start] = [suffix_bound([row[p] for row in rows], start) for p in (-1, 1)]
        records[shape] = dict(first_order_partner_absent=absent, whole=bounds[0], long=bounds[first])

    by_level = {}
    for level in range(27, 31):
        dotted = level-24
        flavours = [(i, k, 12-dotted-i-k) for i in range(13-dotted) for k in range(13-dotted-i)]
        total_weights = Counter()
        recovered = Counter()
        bounds = []
        for second in range(dotted+1):
            first_dot = dotted-second
            for theta in flavours:
                w = (first_dot, second, *theta)
                if table[w] != [branching(w).get(s, 0) for s in shapes]:
                    raise ArithmeticError("The dotted and flavour character differs")
                total_weights.update(branching(w))
        for second in range(dotted//2+1):
            first_dot = dotted-second
            copies = Counter()
            for theta in flavours:
                current = branching((first_dot, second, *theta))
                previous = branching((first_dot+1, second-1, *theta)) if second else {}
                for s in shapes:
                    m = current.get(s, 0) - previous.get(s, 0)
                    if m < 0:
                        raise ArithmeticError("Negative dotted highest-weight multiplicity")
                    copies[s] += (first_dot-second+1)*m
            recovered.update(copies)
            # Restrict the slot character to dotted and flavour permutations.
            # Each odd cycle contributes its permutation sign and three choices of flavour.
            cycles = Counter()
            dotted_shape = (first_dot, second) if second else (first_dot,)
            for d, dsize in permutations_by_type(dotted).items():
                for f, fsize in permutations_by_type(12-dotted).items():
                    union = tuple(sorted(d+f, reverse=True))
                    cycles[union] += (dsize*fsize*character(dotted_shape, d)
                                      * (-1)**(12-dotted-len(f))*3**len(f))
            order = factorial(dotted)*factorial(12-dotted)
            for s in shapes:
                multiplicity = sum(value*character(s, key) for key, value in cycles.items())
                if order*copies[s] != (first_dot-second+1)*multiplicity:
                    raise ArithmeticError(("Direct dotted character projection differs", level, s, second))
            whole = long_only = 0
            for s, rec in records.items():
                if second == 0:
                    whole += copies[s]*sum(rec["whole"])
                elif rec["first_order_partner_absent"] and (level <= 28 or second < 2):
                    long_only += copies[s]*sum(rec["long"])
            bounds.append(dict(dotted_highest=[first_dot, second], no_incoming_spin=whole,
                               reverse_ward=long_only))
        if recovered != total_weights:
            raise ArithmeticError("The dotted multiplets do not exhaust the ordinary weights")
        by_level[level] = dict(dotted_multiplets=bounds,
                               additional=sum(row["no_incoming_spin"] + row["reverse_ward"] for row in bounds))
    gain = sum(row["additional"] for row in by_level.values())
    return dict(colours=3, degree=12, input_sha256=pins, first_ward_length=first,
                diagrams=[dict(diagram=s, **record) for s, record in records.items()], by_level=by_level,
                additional_permanent_lower=gain, previous_full_window_lower=earlier["full_window_permanent_lower"],
                full_window_permanent_lower=earlier["full_window_permanent_lower"]+gain)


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
        raise ArithmeticError("The wide degree-twelve survival bounds differ")
    print(result["additional_permanent_lower"], result["full_window_permanent_lower"])
