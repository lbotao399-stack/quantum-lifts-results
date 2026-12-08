"""Second character calculation using alternants, permutation roots and separated Taylor factors."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
import gzip
from itertools import permutations
import json
from math import factorial, prod
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np


@cache
def shapes(total, slots, bound):
    if not slots:
        return ((),) if not total else ()
    return tuple((i, *tail) for i in range(min(total, bound), -1, -1)
                 for tail in shapes(total-i, slots-1, i))


@cache
def assignments(cycles, powers):
    if not cycles:
        return int(not any(powers))
    total = 0
    for i, value in enumerate(powers):
        if value >= cycles[0]:
            tail = (*powers[:i], value-cycles[0], *powers[i+1:])
            total += assignments(cycles[1:], tuple(sorted(tail, reverse=True)))
    return total


@cache
def alternant(shape, cycles):
    total = 0
    for order in permutations(range(len(shape))):
        powers = tuple(v-i+j for i, (v, j) in enumerate(zip(shape, order, strict=True)))
        if min(powers) >= 0:
            inversions = sum(i > j for index, i in enumerate(order) for j in order[index+1:])
            total += (-1)**inversions * assignments(cycles, tuple(sorted(powers, reverse=True)))
    return total


def squared_type(cycles):
    action = []
    for length in cycles:
        begin = len(action)
        action.extend(begin + (i+1) % length for i in range(length))
    unseen = set(range(len(action)))
    sizes = []
    while unseen:
        j = min(unseen)
        size = 0
        while j in unseen:
            unseen.remove(j)
            size += 1
            j = action[action[j]]
        sizes.append(size)
    return tuple(sorted(sizes, reverse=True))


def square_roots(cycles):
    result = 1
    for k, m in Counter(cycles).items():
        result *= sum(factorial(m) * k**p // (2**p * factorial(p) * factorial(m-2*p))
                      for p in range(m//2+1) if k % 2 or m == 2*p)
    return result


@cache
def permutations_by_type(size):
    if not size:
        return {(): 1}
    types = Counter()
    for length in range(1, size+1):
        # Choose and order the other entries in the cycle with the least element.
        factor = factorial(size-1)//factorial(size-length)
        for rest, count in permutations_by_type(size-length).items():
            types[tuple(sorted((*rest, length), reverse=True))] += factor*count
    return types


@cache
def subtypes(cycles):
    result = Counter({(): 1})
    for k in cycles:
        result.update({(*p, k): v for p, v in list(result.items())})
    return result


@cache
def colour(n, cycles):
    square = squared_type(cycles)
    if n == 0:
        trace = prod(k**m * factorial(m) for k, m in Counter(cycles).items())
        transpose = square_roots(square)
    else:
        types = shapes(sum(cycles), n, sum(cycles))
        trace = sum(alternant(s, cycles)**2 for s in types)
        transpose = sum(alternant(s, square) for s in types)
    for smaller, count in subtypes(cycles).items():
        if smaller != cycles:
            a, b = colour(n, smaller)
            trace -= count*a
            transpose -= count*b
    return trace, transpose


def load_native(repository, certificates, n):
    sys.path.insert(0, str(repository / "algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync"))
    from su_trace_adapter_v1 import conjugate_word

    expected = {}
    with ZipFile(certificates / f"su{n}.zip") as archive:
        for member in archive.namelist():
            if not member.startswith("cochains-"):
                continue
            data = json.loads(gzip.decompress(archive.read(member)))["body"]["data"]
            formal_trace = 0
            finite_trace = Fraction(0)
            for sector in data["sectors"]:
                words = [tuple(tuple((a, b, tuple(s)) for a, b, s in trace) for trace in word)
                         for word in sector["words"]]
                positions = {w: i for i, w in enumerate(words)}
                for w in words:
                    sign, image = conjugate_word(w)
                    formal_trace += sign * (image == w)
                for i, pivot in enumerate(sector["basis"]):
                    sign, image = conjugate_word(words[pivot])
                    finite_trace += sign * Fraction(sector["coordinates"][positions[image]][i])
            if finite_trace.denominator != 1:
                raise ArithmeticError("Nonintegral trace of native reversal")
            for parity in (-1, 1):
                key = (*data["charge"], data["length"], parity)
                values = data["formal"]+parity*formal_trace, data["dimension"]+parity*int(finite_trace)
                if any(v % 2 for v in values) or key in expected:
                    raise ArithmeticError("Invalid native parity sector")
                expected[key] = tuple(v//2 for v in values)
    return expected


def calculate(repository, data, certificates):
    results = []
    for n, cutoff in ((3, 30), (4, 28)):
        cap = cutoff // 2
        weights = [(a, b, i, j, k) for a in range(cutoff//3+1) for b in range(a+1)
                   for i in range(cap+1) for j in range(i+1) for k in range(j+1)
                   if 3*(a+b)+2*(i+j+k) <= cutoff]
        index = {w: i for i, w in enumerate(weights)}
        a, b, i, j, k = np.array(weights, dtype=int).T
        @cache
        def separated(cycles):
            dots = [1] + [0]*cap
            theta = [1] + [0]*cap
            for length in cycles:
                for d in range(length, cap+1):
                    dots[d] += dots[d-length]
                for d in range(cap, length-1, -1):
                    theta[d] += (-1)**(length-1) * theta[d-length]
            dots = np.array(dots, dtype=object)
            theta = np.array(theta, dtype=object)
            return dots[a]*dots[b]*theta[i]*theta[j]*theta[k]

        expected = {}
        for length in range(cap+1):
            types = permutations_by_type(length)
            if sum(types.values()) != factorial(length):
                raise ArithmeticError("Invalid cycle counts")
            accum = {(g, p): np.zeros(len(weights), dtype=object) for g in (0, n) for p in (-1, 1)}
            for cycles, count in types.items():
                letters = sum(((-1)**(length-len(s)) * mult * separated(s) for s, mult in subtypes(cycles).items()),
                              np.zeros(len(weights), dtype=object))
                for g in (0, n):
                    trace, transposed = colour(g, cycles)
                    for parity in (-1, 1):
                        accum[g, parity] += count*(trace + parity*(-1)**length*transposed)*letters
            for key, row in accum.items():
                den = 2*factorial(length)
                if np.any(row % den) or np.any(row < 0):
                    raise ArithmeticError("Invalid independently reconstructed multiplicity")
                expected[length, *key] = row//den
        native = load_native(repository, certificates, n)
        direct_count = len(native)
        checks = 0
        with gzip.open(data / f"su{n}-blocks.csv.gz", "rt") as domain, gzip.open(data / f"su{n}-cochains.csv.gz", "rt") as table:
            if next(table).strip() != next(domain).strip()+",stable,finite,relations":
                raise ValueError("Incorrect native columns")
            for original, row in zip(domain, table, strict=True):
                if not row.startswith(original.rstrip()+","):
                    raise ArithmeticError("Table row differs from the registered block")
                group, _, x, y, f, h, z, length, parity, stable, finite, relations = map(int, row.split(","))
                w = (*sorted((x, y), reverse=True), *sorted((f, h, z), reverse=True))
                observed = (stable, finite)
                if (group != n or observed != tuple(expected[length, g, parity][index[w]] for g in (0, n))
                        or relations != stable - finite or min(stable, finite, relations) < 0):
                    raise ArithmeticError(("Incorrect full native block", row))
                key = (x, y, f, h, z, length, parity)
                if key in native and observed != native.pop(key):
                    raise ArithmeticError(("Polynomial trace-basis parity differs", key))
                checks += 1
        if native:
            raise ArithmeticError("Some independent native trace bases were omitted")
        results.append(dict(colours=n, checked_rows=checks, checked_native_polynomial_blocks=direct_count))
        separated.cache_clear()
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--charge-certificates", type=Path, default=Path(__file__).resolve().parents[1]/"charge_fibre_discovery_20261205/data")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = p.parse_args()
    rows = calculate(args.repository.resolve(), args.data, args.charge_certificates)
    if args.out:
        args.out.write_text(json.dumps(rows, indent=2)+"\n")
    elif json.loads(args.verify.read_bytes()) != rows:
        raise ArithmeticError("The independent full-domain review differs")
    print(rows)
