"""Independent integer character census for the three wide target diagrams.

Jacobi--Trudi characters and an occupancy recurrence replace the inherited
Murnaghan--Nakayama and inclusion-exclusion implementations. Both complete
charge-conjugation parities are retained.
"""
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import permutations, product
from math import comb, factorial, prod
from pathlib import Path
import argparse
import json

PACKAGE = Path(__file__).resolve().parent


@cache
def partitions(n, maximum=None):
    if n == 0:
        return ((),)
    maximum = min(n, maximum if maximum is not None else n)
    return tuple((k,) + q for k in range(maximum, 0, -1)
                 for q in partitions(n-k, k))


def class_size(cycles):
    return factorial(sum(cycles)) // prod(k ** n * factorial(n)
                                          for k, n in Counter(cycles).items())


@cache
def ordered_cycle_bins(cycles, required):
    """Assign labelled permutation cycles to bins with prescribed degrees."""
    if not cycles:
        return int(all(n == 0 for n in required))
    k = cycles[0]
    total = 0
    for i, n in enumerate(required):
        if n >= k:
            after = list(required)
            after[i] -= k
            total += ordered_cycle_bins(cycles[1:], tuple(after))
    return total


@cache
def character(shape, cycles):
    """Integral Schur character from the Jacobi--Trudi determinant."""
    assert sum(shape) == sum(cycles)
    if not shape:
        return 1
    total = 0
    for sigma in permutations(range(len(shape))):
        required = tuple(shape[i] - i + sigma[i] for i in range(len(shape)))
        if min(required) < 0:
            continue
        inversions = sum(sigma[i] > sigma[j] for i in range(len(shape))
                         for j in range(i+1, len(shape)))
        total += (-1) ** inversions * ordered_cycle_bins(cycles, required)
    return total


@cache
def endomorphism_traces(cycles):
    squared = tuple(sorted((k if k % 2 else k//2 for k in cycles
                            for _ in range(1 if k % 2 else 2)), reverse=True))
    shapes = [p for p in partitions(sum(cycles)) if len(p) <= 3]
    return (sum(character(p, cycles) ** 2 for p in shapes),
            sum(character(p, squared) for p in shapes))


@cache
def adjoint_traces(cycles):
    counts = Counter(cycles)
    sizes = sorted(counts)
    ordinary = transpose = 0
    for multiplicities in product(*(range(counts[k]+1) for k in sizes)):
        kept = tuple(sorted((k for k, m in zip(sizes, multiplicities)
                             for _ in range(m)), reverse=True))
        coefficient = ((-1) ** (len(cycles) - len(kept))
                       * prod(comb(counts[k], m) for k, m in zip(sizes, multiplicities)))
        a, b = endomorphism_traces(kept)
        ordinary += coefficient * a
        transpose += coefficient * b
    return ordinary, (-1) ** sum(cycles) * transpose


@cache
def onto_intertwiners(slot_cycles, letter_cycles):
    """Count onto equivariant maps by tracking occupied target cycles.

    A d-slot cycle can map to a k-letter cycle precisely when k divides d,
    with k phases. Occupancy records whether each target cycle is hit.
    """
    counts = Counter(letter_cycles)
    lengths = sorted(counts)
    final = tuple(counts[k] for k in lengths)
    states = {(0,) * len(lengths): 1}
    for d in slot_cycles:
        following = Counter()
        for occupied, value in states.items():
            for i, k in enumerate(lengths):
                if d % k:
                    continue
                if occupied[i]:
                    following[occupied] += value * occupied[i] * k
                if occupied[i] < final[i]:
                    after = list(occupied)
                    after[i] += 1
                    following[tuple(after)] += value * (final[i] - occupied[i]) * k
        states = following
    return states.get(final, 0)


def column(shape, length):
    degree = sum(shape)
    totals = {-1: 0, 1: 0}
    for letter_cycles in partitions(length):
        numerator = sum(class_size(slots) * character(shape, slots)
                        * onto_intertwiners(slots, letter_cycles)
                        for slots in partitions(degree))
        multiplicity, remainder = divmod(numerator, factorial(degree))
        assert remainder == 0
        ordinary, conjugated = adjoint_traces(letter_cycles)
        coefficient = (class_size(letter_cycles)
                       * (-1) ** (length - len(letter_cycles)) * multiplicity)
        for parity in (-1, 1):
            totals[parity] += coefficient * (ordinary + parity * conjugated)
    for parity in (-1, 1):
        totals[parity], remainder = divmod(totals[parity], 2 * factorial(length))
        assert remainder == 0 and totals[parity] >= 0
    return totals


def calculate():
    old_path = PACKAGE.parent / "su3_second_reverse_ward_20261207/data/wide-target-cochains.json"
    diagrams = []
    for shape in ((7, 5), (6, 6), (6, 5, 1)):
        rows = []
        for length in range(1, 13):
            values = column(shape, length)
            rows.append(dict(length=length, negative=values[-1], positive=values[1]))
        diagrams.append(dict(diagram=list(shape), cochains=rows))
    assert diagrams == json.loads(old_path.read_bytes())
    # The (6,5) even rotation type tensored with one odd slot obeys the
    # one-box Pieri rule. Each admissible added box has multiplicity one.
    base = (6, 5)
    added = []
    for row in range(len(base) + 1):
        candidate = list(base) + [0]
        candidate[row] += 1
        if all(candidate[i] >= candidate[i+1] for i in range(len(candidate)-1)):
            added.append([n for n in candidate if n])
    assert added == [[7, 5], [6, 6], [6, 5, 1]]
    dims = {length: sum(c["cochains"][length-1]["negative"]
                        + c["cochains"][length-1]["positive"] for c in diagrams)
            for length in range(1, 13)}
    return dict(schema="su3-wide-independent-integer-character-v1",
                weight_dotted_first=[6, 5, 1, 0, 0],
                decomposition=[dict(diagram=s, multiplicity=1) for s in added],
                diagrams=diagrams, complete_cochain_dimensions=dims,
                inherited_census_sha256=sha256(old_path.read_bytes()).hexdigest(),
                implementation_sha256=sha256(Path(__file__).read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--output", type=Path)
    group.add_argument("--verify", type=Path)
    args = parser.parse_args()
    record = calculate()
    if args.verify:
        assert json.loads(args.verify.read_bytes()) == json.loads(json.dumps(record))
    else:
        args.output.write_text(json.dumps(record, indent=2) + "\n")
    print("72 parity counts and the three full target summands agree exactly.")
