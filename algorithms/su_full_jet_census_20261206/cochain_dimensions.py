"""Compute both conjugation characters and the finite-colour identity dimension on every native block."""
import argparse
from collections import Counter
from functools import cache
from gzip import GzipFile, open as gzip_open
from hashlib import sha256
from itertools import product
import json
from math import comb, factorial, prod
from pathlib import Path
import sys

import numpy as np

from frontier import CUTOFFS, HEADER, review


@cache
def cycle_subsets(cycles):
    counts = Counter(cycles)
    lengths = sorted(counts, reverse=True)
    result = []
    for sizes in product(*(range(counts[k] + 1) for k in lengths)):
        kept = tuple(k for k, m in zip(lengths, sizes, strict=True) for _ in range(m))
        sign = (-1)**(len(cycles) - len(kept))
        choices = prod(comb(counts[k], m) for k, m in zip(lengths, sizes, strict=True))
        result.append((kept, sign * choices))
    return result


def colour_traces(repository):
    runtime = repository / "algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/src"
    sys.path.insert(0, str(runtime))
    from exact_dims import character, partitions

    @cache
    def endomorphisms(n, cycles):
        squared = tuple(sorted((k if k % 2 else k // 2 for k in cycles for _ in range(1 if k % 2 else 2)), reverse=True))
        shapes = [shape for shape in partitions(sum(cycles)) if len(shape) <= n]
        return (sum(character(shape, cycles)**2 for shape in shapes),
                sum(character(shape, squared) for shape in shapes))

    def adjoints(n, cycles):
        ordinary = transposed = 0
        for kept, coefficient in cycle_subsets(cycles):
            a, b = endomorphisms(n, kept)
            ordinary += coefficient * a
            transposed += coefficient * b
        return ordinary, (-1)**sum(cycles) * transposed
    return adjoints


def charge_slots(maximum):
    weights = []
    for level in range(maximum + 1):
        for dots in range(level // 3 + 1):
            remaining = level - 3 * dots
            if remaining % 2:
                continue
            theta = remaining // 2
            weights.extend((a, dots - a, i, j, theta - i - j) for a in range(dots + 1)
                           for i in range(theta + 1) for j in range(theta - i + 1))
    return weights


def compute(repository, cutoffs=CUTOFFS):
    maximum = max(cutoffs.values())
    cap = maximum // 2
    weights = charge_slots(maximum)
    locations = {w: i for i, w in enumerate(weights)}
    dominant = [i for i, w in enumerate(weights) if w[0] >= w[1] and w[2] >= w[3] >= w[4]]
    slots = {weights[index]: position for position, index in enumerate(dominant)}
    groups = (*cutoffs, cap)
    dimensions = {n: np.zeros((2, cap + 1, len(slots)), dtype=object) for n in groups}
    adjoints = colour_traces(repository)

    @cache
    def shift(axis, step):
        source, target = [], []
        for i, w in enumerate(weights):
            v = list(w)
            v[axis] += step
            j = locations.get(tuple(v))
            if j is not None:
                source.append(i)
                target.append(j)
        return np.array(source, dtype=np.intp), np.array(target, dtype=np.intp)

    def times_cycle(values, size):
        sign = (-1)**(size - 1)
        result = values.copy()
        for axis in range(5):
            step = size
            while step * (3 if axis < 2 else 2) <= maximum:
                src, dest = shift(axis, step)
                result[dest] += (1 if axis < 2 else sign) * result[src]
                if axis >= 2:
                    break
                step *= 2
        return sign * (result - values)

    def visit(cycles, size, values):
        counts = Counter(cycles)
        count = factorial(size) // prod(k**m * factorial(m) for k, m in counts.items())
        selected = values[dominant]
        for n in groups:
            trace, twisted = adjoints(n, cycles)
            for index, parity in enumerate((-1, 1)):
                coefficient = count * (trace + parity * twisted)
                if coefficient:
                    dimensions[n][index, size] += coefficient * selected
        for k in range(cycles[-1] if cycles else 1, cap - size + 1):
            visit((*cycles, k), size + k, times_cycle(values, k))

    vacuum = np.zeros(len(weights), dtype=object)
    vacuum[locations[(0, 0, 0, 0, 0)]] = 1
    visit((), 0, vacuum)
    for array in dimensions.values():
        for size in range(cap + 1):
            denominator = 2 * factorial(size)
            if np.any(array[:, size] % denominator) or np.any(array[:, size] < 0):
                raise ArithmeticError("Nonintegral or negative conjugation multiplicity")
            array[:, size] //= denominator
    return dimensions, slots, cap


def record(repository, directory, verify):
    if review(directory) != json.loads((directory / "domain.json").read_bytes()):
        raise ArithmeticError("The registered charge inventory differs")
    dimensions, slots, stable = compute(repository)
    summary = []
    for n in CUTOFFS:
        destination = directory / f"su{n}-cochains.csv.gz"
        counts = Counter()
        digest = sha256()
        domain = gzip_open(directory / f"su{n}-blocks.csv.gz", "rb")
        output = gzip_open(destination, "rb") if verify else GzipFile(destination, "wb", mtime=0)
        def emit(line):
            digest.update(line)
            if verify:
                if output.readline() != line:
                    raise ArithmeticError("The regenerated cochain dimensions differ")
            else:
                output.write(line)
        with domain, output:
            if domain.readline() != HEADER:
                raise ValueError("Wrong native domain")
            emit(HEADER.rstrip() + b",stable,finite,relations\n")
            for line in domain:
                _, _, a, b, i, j, k, size, parity = map(int, line.split(b","))
                index = slots[(*sorted((a, b), reverse=True), *sorted((i, j, k), reverse=True))]
                position = ((parity + 1)//2, size, index)
                full, finite = (int(dimensions[g][position]) for g in (stable, n))
                if finite > full:
                    raise ArithmeticError("The finite quotient exceeds its trace cover")
                emit(line.rstrip() + f",{full},{finite},{full-finite}\n".encode())
                counts["blocks"] += 1
                counts["empty"] += int(finite == 0)
                counts["nonempty"] += int(finite > 0)
                counts["with_relations"] += int(full > finite)
                counts["finite_dimension"] += finite
                counts["relation_dimension"] += full - finite
            if verify and output.read(1):
                raise ArithmeticError("Unexpected cochain rows")
        summary.append(dict(colours=n, **counts, csv_sha256=digest.hexdigest()))
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", type=Path, metavar="DIRECTORY")
    mode.add_argument("--verify", type=Path, metavar="DIRECTORY")
    a = p.parse_args()
    folder = a.write or a.verify
    rows = record(a.repository.resolve(), folder, bool(a.verify))
    pin = folder / "cochains.json"
    if a.write:
        pin.write_text(json.dumps(rows, indent=2) + "\n")
    elif json.loads(pin.read_bytes()) != rows:
        raise ArithmeticError("The full-domain counts differ")
    for row in rows:
        print(row)
