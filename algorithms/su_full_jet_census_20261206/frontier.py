"""Enumerate and audit the native SU(3)/SU(4) charge, length and conjugation blocks."""
import argparse
from collections import Counter
from gzip import GzipFile, open as gzip_open
from hashlib import sha256
from itertools import product
import json
from pathlib import Path


CUTOFFS = {3: 30, 4: 28}
HEADER = b"N,j,n_plus,n_minus,theta_1,theta_2,theta_3,Y,C\n"


def blocks(colours, cutoff):
    for level in range(cutoff + 1):
        for dotted in range(level // 3 + 1):
            remainder = level - 3 * dotted
            if remainder % 2:
                continue
            theta = remainder // 2
            for plus in range(dotted + 1):
                for first in range(theta + 1):
                    for second in range(theta - first + 1):
                        charge = (plus, dotted - plus, first, second, theta - first - second)
                        for length, parity in product(range(dotted + theta + 1), (-1, 1)):
                            yield (colours, level, *charge, length, parity)


def independent_counts(cutoff):
    # Coefficients of the five geometric series, with one additional counter
    # for the sum of the five native exponents.
    counts, exponents = [1] + [0] * cutoff, [0] * (cutoff + 1)
    for degree in (3, 3, 2, 2, 2):
        for j in range(degree, cutoff + 1):
            counts[j] += counts[j - degree]
            exponents[j] += exponents[j - degree] + counts[j - degree]
    return [2 * (n + total) for n, total in zip(counts, exponents, strict=True)]


def write(folder):
    for n, cutoff in CUTOFFS.items():
        path = folder / f"su{n}-blocks.csv.gz"
        with path.open("wb") as raw, GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as out:
            out.write(HEADER)
            for row in blocks(n, cutoff):
                out.write((",".join(map(str, row)) + "\n").encode("ascii"))


def review(folder):
    results = []
    for n, cutoff in CUTOFFS.items():
        digest = sha256()
        seen, charges = set(), set()
        levels = Counter()
        with gzip_open(folder / f"su{n}-blocks.csv.gz", "rb") as stream:
            header = stream.readline()
            if header != HEADER:
                raise ValueError("Unexpected manifest columns")
            digest.update(header)
            for line in stream:
                digest.update(line)
                colours, level, plus, minus, first, second, third, length, parity = map(int, line.split(b","))
                weight = (plus, minus, first, second, third)
                identity = (*weight, length, parity)
                if (colours != n or level != 3 * (plus + minus) + 2 * (first + second + third)
                        or not 0 <= level <= cutoff or min(weight) < 0 or not 0 <= length <= sum(weight)
                        or parity not in (-1, 1) or identity in seen):
                    raise ArithmeticError("Invalid or repeated native block")
                seen.add(identity)
                charges.add(weight)
                levels[level] += 1
        if [levels[j] for j in range(cutoff + 1)] != independent_counts(cutoff):
            raise ArithmeticError("The independent five-variable count disagrees")
        results.append(dict(colours=n, cutoff=cutoff, ordinary_weights=len(charges), blocks=len(seen),
                            by_level=[levels[j] for j in range(cutoff + 1)], csv_sha256=digest.hexdigest()))
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", type=Path, metavar="DIRECTORY")
    mode.add_argument("--verify", type=Path, metavar="DIRECTORY")
    args = p.parse_args()
    folder = args.write or args.verify
    if args.write:
        write(folder)
    rows = review(folder)
    pin = folder / "domain.json"
    if args.write:
        pin.write_text(json.dumps(rows, indent=2) + "\n")
    elif json.loads(pin.read_bytes()) != rows:
        raise ArithmeticError("The expanded native domain differs from its registration")
    for row in rows:
        print(row["colours"], row["ordinary_weights"], row["blocks"], row["csv_sha256"])
