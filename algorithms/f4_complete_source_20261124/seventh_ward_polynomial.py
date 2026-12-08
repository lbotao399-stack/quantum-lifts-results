"""Check every rational Ward coefficient, retaining four external colours per batch."""
import argparse
from collections import defaultdict
from functools import cache
import json
from math import gcd, lcm
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from flint import fmpq

from seventh_extremal_kernel import certified_kernel
from seventh_minimal_scalar import CARTAN_POWERS, MinimalPower
from seventh_spectators import native_paths


def extremal_vectors(packet, vectors, harmonic, power):
    result = []
    for vector in vectors:
        seeds = defaultdict(fmpq)
        for multiplier, column in zip(vector, packet["columns"], strict=True):
            if not multiplier:
                continue
            i, j = column["ghosts"]
            for *indices, x in column["seed"]:
                word = tuple(indices)
                seeds[2*i+j, word] += multiplier*x*harmonic.low_sign[5, j]
                if i != j:
                    other, sign = power.reverse(word)
                    phase = harmonic.phase[5, j]/harmonic.phase[5, i]
                    seeds[2*j+i, other] += multiplier*x*harmonic.low_sign[5, i]*sign*phase
        scale = lcm(*(int(x.denominator) for x in seeds.values()))
        result.append([(channel, word, int(scale*x)) for (channel, word), x in seeds.items() if x])
    return result


def write_graph(path, colour, power, seeds, colours):
    from colour import items, prepend

    observations = []
    for r in colours:
        pairs = []
        for pair, coefficient in colour.delta[r].items():
            a, b = items(pair)
            for first, second, x in ((a, b, coefficient), (b, a, -coefficient)):
                u, left_sign = prepend(first, colour.high[4][0])
                v, right_sign = prepend(second, colour.low[4, 0])
                if left_sign and right_sign:
                    pairs.append((u, v, left_sign*right_sign*x))
        observations.append((r, colour.weights[r], pairs))
    write_operators(path, colour, power, seeds, observations)


def write_operators(path, colour, power, seeds, observations):
    high = {colour.weight(h): (i, h) for i, h in enumerate(colour.high[5])}
    low = {colour.weight(colour.low[5, j]): (j, colour.low[5, j]) for j in range(2)}
    nodes, denominators = [], []

    def append(weight, seed, output, edges):
        # If child j stores d_j times its rational polynomial, multiply the
        # parent by the least common denominator of all coefficients x/d_j.
        scale = lcm(*(denominators[j]*int(x.denominator)//gcd(denominators[j], int(x.numerator))
                      for j, _, x in edges))
        integers = []
        for j, root, x in edges:
            value = scale*x/denominators[j]
            if value.denominator != 1:
                raise ArithmeticError("Nonintegral cleared operator")
            integers.append((j, root, int(value)))
        denominators.append(scale)
        nodes.append((weight, seed, output, integers))
        return len(nodes)-1

    @cache
    def descend(u, v):
        left, right = colour.weight(u), colour.weight(v)
        weight = tuple(x+y for x, y in zip(left, right))
        extremal = left in high
        if extremal:
            i, h = high[left]
            if u != h:
                return None
            if right in low:
                j, bottom = low[right]
                return append(weight, 2*i+j, -1, []) if v == bottom else None
        w, direction = (right, -1) if extremal else (left, 1)
        shifted = tuple(x+direction*y for x, y in zip(w, colour.rho2))
        denominator = 90-colour.scalar_product(w, shifted)
        if denominator <= 0:
            return None
        terms = defaultdict(fmpq)
        for e, f, metric in colour.roots:
            factor = 2*metric/denominator
            if extremal:
                for other, x in colour.act(f, v).items():
                    terms[descend(u, other), e] += factor*x
            else:
                for other, x in colour.act(e, u).items():
                    terms[descend(other, v), f] += factor*x
                    for last, y in colour.act(f, v).items():
                        terms[descend(other, last), -1] -= factor*x*y
        edges = [(j, r, x) for (j, r), x in terms.items() if j is not None and x]
        return append(weight, -1, -1, edges) if edges else None

    for label, weight, pairs in observations:
        terms = defaultdict(fmpq)
        for u, v, x in pairs:
            terms[descend(u, v)] += x
        edges = [(j, -1, x) for j, x in terms.items() if j is not None and x]
        append(weight, -1, label, edges)
    descend.cache_clear()

    weights = sorted({row[0] for row in nodes})
    indices = {w: j for j, w in enumerate(weights)}
    with path.open("w") as stream:
        def line(*parts):
            print(*parts, file=stream)
        line(power.degree, len(weights), len(nodes))
        for w in (*power.weights, *weights):
            line(*w)
        for action in power.letters:
            entries = [(i, j, x) for i, image in enumerate(action) for j, x in image.items()]
            line(len(entries))
            for entry in entries:
                line(*entry)
        for weight, seed, output, edges in nodes:
            line(indices[weight], seed, output, len(edges))
            for edge in edges:
                line(*edge)
        line(len(seeds))
        for relation in seeds:
            line(len(relation))
            for channel, word, value in relation:
                line(channel, *word, value)


def check(repository, minimal, packet, minor, engine):
    data, vectors, checked = certified_kernel(packet, minor)
    page = native_paths(repository)
    sys.path.insert(0, str(page.parent / "eight_albert_review"))
    from colour import Colour
    from first_page_tower import Harmonics

    colour = Colour()
    power = MinimalPower(minimal, colour, CARTAN_POWERS[data["scalar"]])
    seeds = extremal_vectors(data, vectors, Harmonics(colour), power)
    sizes = {w: len(power.words(w)) for w in set(colour.weights)}
    count = sum(sizes[w] for w in colour.weights)
    if count != checked["possible_rows"] or checked["external_colours"] != 52:
        raise ArithmeticError("The independent count of Ward coordinates differs")
    with TemporaryDirectory() as temp:
        graph = Path(temp)/"operators.txt"
        for first in range(0, 52, 4):
            colours = range(first, first+4)
            write_graph(graph, colour, power, seeds, colours)
            output = subprocess.check_output([engine, graph], text=True)
            rows = [tuple(map(int, line.split())) for line in output.splitlines()]
            expected = [(j, r, sizes[colour.weights[r]]) for j in range(len(vectors)) for r in colours]
            if sorted(rows) != expected:
                raise ArithmeticError("A native coordinate block is missing or duplicated")
    return [dict(vector=j, colours=52, coordinates=count, nonzero=0) for j in range(len(vectors))]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("repository", "minimal", "packet", "minor", "engine"):
        parser.add_argument("--"+key, required=True, type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", type=Path)
    mode.add_argument("--out", type=Path)
    args = parser.parse_args()
    result = check(args.repository.resolve(), args.minimal, args.packet, args.minor, args.engine.resolve())
    raw = (json.dumps(result, indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The all-colour substitution differs")
    print(sum(row["coordinates"] for row in result), "rational coefficients vanish")
