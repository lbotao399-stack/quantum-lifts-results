"""Resolve the Taylor types of the two remaining SU(3) order-two sources."""
import argparse
from collections import Counter
from functools import cache
from itertools import product
import json
from math import factorial, prod
from pathlib import Path

from bmn_taylor_descendants import weyl_shifts
from cochain_dimensions import colour_traces, cycle_subsets
from degree_eleven_rotations import rotation_character
from degree_ten_census import digest, read
from review_cochain_dimensions import permutations_by_type
from schur_census import characters
from schur_characters import branching, partitions, transpose


@cache
def equivariant_surjections(slots, letters):
    """Count onto maps intertwining the two given permutations."""
    return sum(coefficient * prod(sum(k for k in kept if d % k == 0) for d in slots)
               for kept, coefficient in cycle_subsets(letters))


def polarized_column(shape, length, colour, character):
    degree = sum(shape)
    slot_types = [(s, size * character(shape, s)) for s, size in permutations_by_type(degree).items()]
    total = Counter()
    for letters, size in permutations_by_type(length).items():
        multiplicity, remainder = divmod(
            sum(value * equivariant_surjections(s, letters) for s, value in slot_types if value),
            factorial(degree))
        if remainder:
            raise ArithmeticError("The induced slot character is not integral")
        trace, conjugated = colour(3, letters)
        factor = size * (-1)**(length - len(letters)) * multiplicity
        for parity in (-1, 1):
            total[parity] += factor * (trace + parity * conjugated)
    for parity in (-1, 1):
        total[parity], remainder = divmod(total[parity], 2 * factorial(length))
        if remainder or total[parity] < 0:
            raise ArithmeticError("Invalid projected cochain dimension")
    return total


def calculate(repository, data):
    narrow = data / "su3-narrow-ward.json"
    restriction = data / "su3-degree12-restriction.json"
    counts = data / "su3-cochains.csv.gz"
    shear = repository / "algorithms/su3_j30_classical_ranks/bmn_return/README.md"
    earlier, cartan = read(narrow), read(restriction)
    if (earlier["input_sha256"][restriction.name] != digest(restriction)
            or cartan["kernel"] != [dict(length=9, diagram=[3]*4, copies=1)]
            or digest(shear) != "f31771534023573ad78ee9ed72f54ec6e2db949f3938ada3fd13e92f4f34d095"):
        raise ValueError("The Cartan-kernel line or forward-shear identity differs")
    colour = colour_traces(repository)
    from exact_dims import character
    shapes = [s for s in partitions(14) if len(s) < 3 or s[2] <= 3]
    ordinary = characters(counts, 14)

    @cache
    def highest(w):
        column = Counter()
        for shift, sign in weyl_shifts():
            other = tuple(i + j for i, j in zip(w, shift, strict=True))
            if min(other) >= 0:
                column.update({key: sign * row[1] for key, row in ordinary[other].items()})
        return column

    resolved = {}
    channels = []
    for row in earlier["remaining_channels"]:
        order, parent = row["possible_sources"][0]
        w = tuple(parent)
        if (order != 2 or len(row["possible_sources"]) != 1 or row["lengths"] != {"9": 1}
                or tuple(row["target"]) != (w[0]+2, w[1]+2, *(k-2 for k in w[2:]))):
            raise ValueError("Unexpected second-order source or target")
        types = rotation_character(w, shapes)
        wide = sorted(s for s in types if s[0] > 3)
        remaining = highest(w).copy()
        for s, copies in types.items():
            if s[0] <= 3:
                odd = transpose(s)
                bmn = (0, 0, *odd, *(0 for _ in range(3-len(odd))))
                remaining.subtract({k: copies * n for k, n in highest(bmn).items()})
        new_types = [s for s in wide if s not in resolved]
        if len(new_types) != 1 or any(types[s] != 1 for s in wide):
            raise ArithmeticError("The two highest weights do not isolate the diagrams")
        for s in wide:
            if s in resolved:
                remaining.subtract(resolved[s])
        shape, = new_types
        if any(v < 0 for v in remaining.values()):
            raise ArithmeticError("Negative multiplicity after subtracting the known summands")
        for length in (9, 10, 11):
            direct = polarized_column(shape, length, colour, character)
            if any(remaining[length, p] != direct[p] for p in (-1, 1)):
                raise ArithmeticError(("The polarized and ordinary cochains disagree", shape, length))
        resolved[shape] = remaining
        channels.append(dict(source=w, target=row["target"], rotation_dimension=row["rotation_dimension"],
                             source_length=10, target_length=9, non_BMN_diagrams=wide))

    # The five-fold products in the exterior module pair with the six
    # forward shears into its top line. Record the signs in subset order.
    target_weights = Counter()
    for mask in product((0, 1), repeat=6):
        w = [0, 0, 4, 4, 4]
        for (i, j), occupied in zip(product(range(2), range(3)), mask, strict=True):
            w[i] += occupied
            w[2 + j] -= occupied
        target_weights[tuple(w)] += 1
    if sum(target_weights.values()) != 64 or any(branching(w).get((3,)*4) != m for w, m in target_weights.items()):
        raise ArithmeticError("The forward-shear character differs from the target Schur character")
    top = [w for w in target_weights if sum(w[:2]) == 6]
    fifth = [w for w in target_weights if sum(w[:2]) == 5]
    if top != [(3, 3, 2, 2, 2)] or len(fifth) != 6 or any(target_weights[w] != 1 for w in fifth):
        raise ArithmeticError("The last two exterior powers have unexpected weights")
    return dict(colours=3, input_sha256={p.name: digest(p) for p in (narrow, restriction, counts, shear)},
                channels=channels, cochains=[dict(diagram=s, lengths=[
                    dict(length=y, negative=hs[y, -1], positive=hs[y, 1]) for y in (9, 10, 11)])
                    for s, hs in resolved.items()], fifth_to_top_pairing_diagonal=[(-1)**i for i in range(6)],
                possible_boundary_dimensions_at_levels_29_and_30=[[0, 0], [0, 1], [6, 1]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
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
        raise ArithmeticError("The reduced source receipt differs")
    print(result["cochains"])
