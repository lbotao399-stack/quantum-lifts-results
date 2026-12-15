"""Independent complete invariant dual equations on the SO19 grade-two quotient.

Only the stable ordered basis is read from the old SO15 archive. No archived
pairing, relation, source, rank, dual or correction is used. Enumeration and
all six generator actions are implemented here without producer imports.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
import resource
import tarfile
import time

from flint import fmpq_mat


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
ARCHIVE = ROOT / "algorithms/structural_reduction_20261204/certificates/p10-complete.tar.gz"
WEIGHT = (8, 8, 2, 2, 2)
GENERATORS = ((0, 1), (1, 0), (2, 3), (3, 2), (3, 4), (4, 3))


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def trace_order(trace):
    return sum(trace), trace


def word_order(word):
    return tuple(map(trace_order, word))


@lru_cache(None)
def enumerate_basis(weight):
    if min(weight) < 0:
        return ()
    species = tuple(sorted((trace for trace in product(
        range(min(1, weight[0]) + 1), range(min(1, weight[1]) + 1),
        *(range(value + 1) for value in weight[2:]))
        if sum(trace) > 0 and sum(trace) % 2 == 0), key=trace_order))

    @lru_cache(None)
    def count(index, remaining):
        if not any(remaining):
            return 1
        if index == len(species):
            return 0
        trace = species[index]
        maximum = min(value // step for value, step in zip(remaining, trace) if step)
        if (trace[0] + trace[1]) % 2:
            maximum = min(maximum, 1)
        return sum(count(index + 1, tuple(value - number * step
            for value, step in zip(remaining, trace))) for number in range(maximum + 1))

    rows = []

    def append(index, remaining, word):
        if not any(remaining):
            rows.append(word)
            return
        if index == len(species):
            return
        trace = species[index]
        maximum = min(value // step for value, step in zip(remaining, trace) if step)
        if (trace[0] + trace[1]) % 2:
            maximum = min(maximum, 1)
        for number in range(maximum + 1):
            following = tuple(value - number * step for value, step in zip(remaining, trace))
            if count(index + 1, following):
                append(index + 1, following, word + (trace,) * number)

    dimension = count(0, weight)
    append(0, weight, ())
    require(len(rows) == len(set(rows)) == dimension, "Independent ordered enumeration disagrees with its count")
    return tuple(sorted(rows, key=word_order))


def reorder(word):
    odd = [trace for trace in word if (trace[0] + trace[1]) % 2]
    if len(set(odd)) != len(odd):
        return 0, ()
    inversions = sum(trace_order(left) > trace_order(right)
        for index, left in enumerate(odd) for right in odd[index + 1:])
    return (-1) ** inversions, tuple(sorted(word, key=trace_order))


def act(word, source, target):
    answer = Counter()
    for index, trace in enumerate(word):
        if not trace[source]:
            continue
        if source < 2 and trace[target]:
            continue
        changed = list(trace)
        changed[source] -= 1
        changed[target] += 1
        sign, output = reorder(word[:index] + (tuple(changed),) + word[index + 1:])
        if sign:
            answer[output] += sign * trace[source]
    return {word: value for word, value in answer.items() if value}


def run(out):
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    source_hash = sha256(Path(__file__).read_bytes()).hexdigest()
    basis = enumerate_basis(WEIGHT)
    require(len(basis) == 257, "The complete grade-two ordered quotient does not have 257 coordinates")
    with tarfile.open(ARCHIVE, "r:gz") as archive:
        archived = json.load(archive.extractfile("p10/relations.json"))
    old_basis = tuple(tuple(map(tuple, word)) for word in archived["complete_stable_quotient_basis"])
    require(old_basis == basis and archived["complete_stable_quotient_dimension"] == len(basis),
            "Fresh independent enumeration differs from the entire archived stable basis")
    del archived
    positions = {word: index for index, word in enumerate(basis)}
    equations, entering = [], []
    for source, target in GENERATORS:
        weight = list(WEIGHT)
        weight[source] += 1
        weight[target] -= 1
        incoming = enumerate_basis(tuple(weight))
        columns = []
        for word in incoming:
            column = act(word, source, target)
            require(set(column) <= set(positions), "A complete generator column leaves the balanced basis")
            sparse = sorted((positions[changed], value) for changed, value in column.items())
            columns.append(sparse)
            equations.append([column.get(changed, 0) for changed in basis])
        entering.append(dict(source=source, target=target, incoming_weight=weight,
            incoming_dimension=len(incoming), complete_incoming_basis=incoming, full_columns=columns))
    matrix = fmpq_mat(equations)
    reduced, rank = matrix.rref()
    pivots = [next(column for column in range(len(basis)) if reduced[row, column]) for row in range(rank)]
    free = [column for column in range(len(basis)) if column not in pivots]
    kernel = []
    for column in free:
        values = {column: Fraction(1)}
        for row, pivot in enumerate(pivots):
            if reduced[row, column]:
                values[pivot] = -Fraction(str(reduced[row, column]))
        require(all(sum(Fraction(value) * values.get(index, 0)
            for index, value in enumerate(equation)) == 0 for equation in equations),
            "An invariant dual fails a complete literal incoming generator equation")
        kernel.append([[index, str(value)] for index, value in sorted(values.items())])
    weyl, dimension = [], 0
    for dotted_shift in (0, 1):
        for permutation in permutations((2, 1, 0)):
            parity = sum(permutation[i] < permutation[j] for i in range(3) for j in range(i + 1, 3))
            sign = (-1) ** (parity + dotted_shift)
            shifted = (WEIGHT[0] + dotted_shift, WEIGHT[1] - dotted_shift,
                *(WEIGHT[index + 2] + (2, 1, 0)[index] - permutation[index] for index in range(3)))
            count = len(enumerate_basis(shifted))
            dimension += sign * count
            weyl.append(dict(weight=shifted, sign=sign, dimension=count))
    require(dimension == len(free), "Complete contragredient kernel and independent Weyl count differ")
    require(sha256(Path(__file__).read_bytes()).hexdigest() == source_hash, "Independent source changed during execution")
    result = dict(schema="independent-complete-grade-two-invariant-duals-v1", passed=True,
        source_sha256=source_hash, weight_dotted_first=WEIGHT, complete_basis=basis,
        dimension=len(basis), archive_sha256=sha256(ARCHIVE.read_bytes()).hexdigest(),
        archived_data_used="Only the complete stable ordered basis and its declared dimension; all SO15 coefficients and pairings are excluded",
        complete_generator_equations=entering, equation_count=len(equations), rational_rank=rank,
        free_coordinates=free, complete_dual_kernel=kernel, invariant_dual_dimension=len(free),
        weyl_character_terms=weyl, weyl_character_dimension=dimension,
        all_exact_dual_residuals_zero=True, literal_residuals_checked=len(equations) * len(free),
        no_cochain_projection=True, native_Q0_Q1_executed=False, higher_page_decision=False,
        shared_inputs="Native ordered trace conventions and python-flint rational elimination; no producer implementation imported",
        processor_ns=time.process_time_ns()-cpu, wall_ns=time.monotonic_ns()-wall,
        peak_RSS_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists():
        raise FileExistsError("Independent receipts are immutable; select a new output")
    out.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    print(json.dumps({key: result[key] for key in ("passed", "dimension", "equation_count",
        "rational_rank", "invariant_dual_dimension", "literal_residuals_checked", "processor_ns", "wall_ns")}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()
    run(arguments.out.resolve())
