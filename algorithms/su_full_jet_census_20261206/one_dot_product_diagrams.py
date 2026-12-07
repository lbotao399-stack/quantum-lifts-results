"""Transport the degree-twelve proper-product image and count its new permanent components."""
import argparse
from collections import Counter
import json
from math import factorial
from pathlib import Path

from bmn_sources import SOURCE_BLOBS, highest_columns
from bmn_taylor_descendants import highest_counts, restrict_character
from degree_eleven_rotations import rotation_character
from degree_ten_census import digest, read
from orbit_level import PERMUTATIONS, rename_weight
from review_cochain_dimensions import permutations_by_type
from review_narrow_taylor import cycle_weights
from review_schur_census import coefficients
from schur_characters import branching, transpose


def product_diagrams(repository, data, source, ranks, restriction, indices, review):
    shapes, _ = coefficients(12, repository)
    narrow = {}
    for flavour, blocks in highest_columns(source, 3).items():
        if sum(flavour) == 12:
            if any(b[4] != b[5] for b in blocks):
                raise ArithmeticError("A derivative-free class is missing from the graviton products")
            shape = transpose(tuple(i for i in flavour if i))
            narrow[shape] = {12 - spin: b[4] for spin, b in enumerate(blocks)}
    if (set(narrow) != {s for s in shapes if s[0] <= 3}
            or restriction["kernel"] != [dict(length=9, diagram=[3, 3, 3, 3], copies=1)]
            or restriction["upstream_git_blob"] != SOURCE_BLOBS[3]):
        raise ValueError("The derivative-free kernel and the narrow diagrams have changed")

    ordinary = {}
    for row in ranks["ordinary_product_ranks"]:
        w = tuple(row["weight"])
        orbit = {rename_weight(w, *p) for p in PERMUTATIONS}
        if sum(w) != 12 or w[:2] != (1, 0) or ordinary.keys() & orbit or len(row["by_length"]) != 13:
            raise ValueError("Incorrect one-dot weight or orbit")
        for v in orbit:
            ordinary[v] = Counter({y: h for y, h in enumerate(row["by_length"]) if h})
    highest = highest_counts(ordinary)
    if restrict_character(highest) != ordinary or len(ordinary) != 156:
        raise ArithmeticError("The highest weights do not reproduce the ordinary product character")
    wide = {}
    checked = []
    kernel_shape = (3, 3, 3, 3)
    for w, lengths in sorted(highest.items()):
        multiplicities = rotation_character(w, shapes)
        new = [s for s in multiplicities if s not in narrow]
        if len(new) > 1 or (new and (new[0][0] != 4 or multiplicities[new[0]] != 1)):
            raise ArithmeticError("The one-dot highest weight fails to isolate the fourth column")
        narrow_cohomology = [sum(m * narrow[s].get(y, 0) for s, m in multiplicities.items() if s in narrow)
                             for y in range(13)]
        kernel = [multiplicities.get(kernel_shape, 0) if y == 9 else 0 for y in range(13)]
        lower = [lengths[y] - narrow_cohomology[y] + kernel[y] for y in range(13)]
        if min(lower) < 0 or (not new and any(lower)):
            raise ArithmeticError("The modular character disagrees with the known narrow contribution")
        if new:
            if new[0] in wide:
                raise ValueError("Repeated fourth-column witness")
            wide[new[0]] = lower
        if list(w) == review["weight"]:
            for row in review["lengths"]:
                y = row["length"]
                upper = row["cochains"] - row["incoming"] - row["outgoing"]
                if (upper != narrow_cohomology[y] + lower[y] or row["kernel_upper"] != kernel[y]
                        or row["cochains"] - row["incoming"] - row["joint"] != kernel[y]):
                    raise ArithmeticError("The rational lower and upper bounds do not coincide")
                checked.append(dict(length=y, cohomology=upper, cartan_kernel=kernel[y], wide=lower[y]))

    expected = {tuple(r["diagram"]): r["signed_indices"]
                for r in indices["levels"]["25"]["additional_diagrams"]}
    nonhooks = {s: row for s, row in wide.items() if s[1] != 1}
    if set(nonhooks) != set(expected) or any([sum(row[1::2]), sum(row[0::2])] != expected[s]
                                             for s, row in nonhooks.items()):
        raise ArithmeticError("The transported product multiplicities differ from the polarized index")
    if [row["length"] for row in checked] != list(range(1, 13)):
        raise ValueError("The balanced weight lacks a complete adjacent-map review")
    return ordinary, nonhooks, checked


def level_bounds(records, previous, indices, repository):
    shapes, table = coefficients(12, repository)
    from exact_dims import character
    old = {tuple(r["diagram"]): r for r in previous["diagrams"]}
    levels = {}
    for level in range(25, 31):
        dots = level - 24
        entry = Counter()
        totals = Counter()
        previous_low = {tuple(r["diagram"]): r for r in indices["levels"][str(level)]["additional_diagrams"]
                        } if level <= 26 else {}
        for second in range(dots // 2 + 1):
            first = dots - second
            copies = Counter()
            for i in range(13 - dots):
                for j in range(13 - dots - i):
                    w = (first, second, i, j, 12-dots-i-j)
                    current = branching(w)
                    if table[w] != [current.get(s, 0) for s in shapes]:
                        raise ArithmeticError("The two Taylor character calculations differ")
                    higher = branching((first+1, second-1, *w[2:])) if second else {}
                    for s in records:
                        copies[s] += (first-second+1) * (current.get(s, 0) - higher.get(s, 0))
            totals.update(copies)
            for s, row in records.items():
                if level <= 26:
                    prior = sum(abs(x) for x in previous_low[s]["signed_indices"])
                elif second == 0:
                    prior = sum(old[s]["whole"])
                elif old[s]["first_order_partner_absent"] and (level <= 28 or second < 2):
                    prior = sum(old[s]["long"])
                else:
                    prior = 0
                count = copies[s]
                if count < 0:
                    raise ArithmeticError("Negative dotted highest-weight multiplicity")
                entry.update(product_lower=count*sum(row), previously_counted=count*prior,
                             gain=count*max(0, sum(row)-prior))
        for s in records:
            direct = sum(size*character(s, cycles)*cycle_weights(cycles, dots)[dots]
                         for cycles, size in permutations_by_type(12).items())
            if direct != factorial(12)*totals[s]:
                raise ArithmeticError("The signed twelve-slot cycle character gives another level dimension")
            if level <= 26 and totals[s] != previous_low[s]["weight_multiplicity"]:
                raise ArithmeticError("The old one- and two-dot diagram counts differ")
        levels[level] = dict(entry)
    return levels


def calculate(repository, data, source):
    names = ("su3-one-dot-product-ranks.json", "su3-degree12-restriction.json",
             "su3-levels25-26-indices.json", "su3-degree12-protected-weights.json",
             "su3-level25-rotations-review.json", "su3-level25-one-dot-span-review.json",
             "su3-degree11-complete.json", "su3-level24-dressings.json", "su3-bmn-sources.json")
    ranks, restriction, indices, previous, rotation, span, eleven, prior_level, bmn = [read(data/k) for k in names]
    pins = {k: digest(data/k) for k in (*names, "su3-level25-rotations.zip")}
    if (ranks["prime"] != 1000003 or ranks["input_sha256"][names[5]] != pins[names[5]]
            or previous["input_sha256"][names[2]] != pins[names[2]]
            or indices["input_sha256"][names[6]] != pins[names[6]]
            or rotation["archive_sha256"] != pins["su3-level25-rotations.zip"]
            or rotation["cochains_sha256"] != ranks["input_sha256"]["su3-cochains.csv.gz"]
            or [rotation["minor_prime"], rotation["check_prime"]] != [1000003, 1000033]
            or len(rotation["weights"]) != 1 or rotation["weights"][0]["weight"] != [1, 0, 4, 4, 3]
            or min(eleven["vanishing_through_level"].values()) < 25
            or bmn["upstream_git_blob"] != SOURCE_BLOBS[3] or prior_level["maximum_single_graviton_degree"] >= 11):
        raise ValueError("The integral products, native ranks or page bounds differ")
    ordinary, wide, balanced = product_diagrams(repository, data, source, ranks, restriction, indices,
                                               rotation["weights"][0])
    levels = level_bounds(wide, previous, indices, repository)
    kernel_weights = {}
    for w in ordinary:
        multiplicity = branching(w).get((3, 3, 3, 3), 0)
        if multiplicity:
            kernel_weights[w] = multiplicity
    missing = span["unreached_signed_indices"]
    detected = sum(sum(lengths.values()) for lengths in ordinary.values())
    parent = bmn["by_level"]["22"]
    translations = 2 * parent["classical"]
    if (missing != {"1-0-4-4-3.json": [1, 0]} or kernel_weights != {
            rename_weight((1, 0, 4, 4, 3), *p): 1 for p in PERMUTATIONS}
            or detected != span["dimensions"]["products"] or detected != span["dimensions"]["dimension"]
            or parent["classical"] != parent["gravitons"] or translations != span["dimensions"]["translations"]
            or translations != span["dimensions"]["intersection"]):
        raise ArithmeticError("The one-dot missing products or translations disagree with the native calculation")
    gain = sum(row["gain"] for row in levels.values())
    return dict(colours=3, degree=12, input_sha256=pins, derivative_free_blob=SOURCE_BLOBS[3],
                one_dot=dict(charges=len(ordinary), detected_products=detected,
                             known_kernel_products=sum(kernel_weights.values()),
                             permanent_proper_product_lower=detected+sum(kernel_weights.values()),
                             translations=translations),
                wide_proper_product_lower=[dict(diagram=s, lengths=row) for s, row in sorted(wide.items())],
                exact_balanced_rotation=balanced, levels=levels,
                previous_permanent_lower=previous["full_window_permanent_lower"],
                additional_permanent_lower=gain,
                full_window_permanent_lower=previous["full_window_permanent_lower"] + gain)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--source", type=Path, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = p.parse_args()
    record = calculate(args.repository.resolve(), args.data, args.source)
    raw = (json.dumps(record, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The transported product character differs")
    print(record["one_dot"], record["additional_permanent_lower"], record["full_window_permanent_lower"])
