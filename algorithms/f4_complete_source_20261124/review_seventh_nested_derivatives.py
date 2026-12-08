"""Check a nested-bracket derivative on all four adjoint slots at two primes."""
import argparse
from collections import defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path

from flint import nmod_mat
import numpy as np

from seventh_spectators import native_paths


def canonical(word):
    a, b, c, d = word
    if a == b or c == d:
        return word, 0
    return (min(a, b), max(a, b), min(c, d), max(c, d)), (-1)**((a > b)+(c > d))


def value(colour, amplitude):
    triple = [{0: 1, 5: amplitude}, {1: 1}, {2: 1}]
    signs = {p: (-1)**sum(p[i] > p[j] for i, j in combinations(range(3), 2))
             for p in permutations(range(3))}
    out = defaultdict(int)
    for (i, j, k), a in signs.items():
        for (l, m, n), b in signs.items():
            for entries in product(*(triple[s].items() for s in (i, j, k, l, m, n))):
                labels, factors = zip(*entries)
                factor = a*b
                for x in factors:
                    factor *= x
                for middle, x in colour.br[labels[0]][labels[1]].items():
                    for first, y in colour.br[labels[3]][middle].items():
                        term, sign = canonical((first, labels[2], labels[4], labels[5]))
                        out[term] += factor*x*y*sign
    return {k: x for k, x in out.items() if x}


def native_casimir(colour):
    @cache
    def pair_action(a, b):
        result = []
        for dest, x in colour.omega((a, b)).items():
            if (2*x).denominator != 1:
                raise ArithmeticError("Nonintegral pair action")
            result.append((*dest, int(2*x)))
        return result

    @cache
    def column(word):
        out = defaultdict(int, {word: 4*18})
        for i, j in combinations(range(4), 2):
            for a, b, x in pair_action(word[i], word[j]):
                moved = list(word)
                moved[i], moved[j] = a, b
                dest, sign = canonical(tuple(moved))
                out[dest] += sign*x
        return [(k, x) for k, x in out.items() if x]
    return column


def raised_test(colour, roots, target, prime):
    # Pull only the four requested rows back through the root group elements.
    rows = np.eye(52, dtype=np.int64)[list(target)]
    for root in reversed(roots):
        matrix = np.zeros((52, 52), dtype=np.int64)
        for i in range(52):
            for j, x in colour.br[root][i].items():
                matrix[j, i] = (root+1)*x
        term = rows
        total = rows.copy()
        for n in range(1, 53):
            term = (term@matrix % prime)*pow(n, -1, prime) % prime
            if not np.any(term):
                break
            total = (total+term) % prime
        else:
            raise ArithmeticError("Root group row did not terminate")
        rows = total

    @cache
    def at(word):
        a, b, c, d = word
        left = int(rows[0, a]*rows[1, b]-rows[0, b]*rows[1, a])
        right = int(rows[2, c]*rows[3, d]-rows[2, d]*rows[3, c])
        return left*right % prime
    return at


def check(repository, packet):
    native_paths(repository)
    from colour import Colour
    from intermediate_rank import tensor_multiplicity

    colour = Colour()
    data = json.loads(packet.read_bytes())
    previous = packet.with_name("bracket-derivatives.json")
    if sha256(previous.read_bytes()).hexdigest() != data["previous_sha256"]:
        raise ValueError("The earlier derivative certificate differs")
    prior = json.loads(previous.read_bytes())
    known = {tuple(r["highest"]) for r in prior["types"] if r["additional_copies"]}
    levels = sorted(map(int, data["casimir_spectrum"]))
    raw_key, highest = (0, 1, 0, 5), (19, 20, 46, 47)
    plus, minus = value(colour, 1), value(colour, -1)
    dif = {k: Fraction(plus.get(k, 0)-minus.get(k, 0), 2) for k in set(plus) | set(minus)}
    v = {k: x.numerator for k, x in dif.items() if x}
    if (any(x.denominator != 1 for x in dif.values())
            or [[*k, x] for k, x in sorted(v.items())] != data["native_derivative"]):
        raise ArithmeticError("The direct finite difference disagrees")
    column = native_casimir(colour)
    receipts = []
    for prime in (1009, 1013):
        raised = raised_test(colour, data["positive_root_order"], highest, prime)
        power = v
        moments = []
        for i in range(len(levels)+1):
            moments.append([power.get(raw_key, 0), sum(x*raised(k) for k, x in power.items()) % prime])
            if i < len(levels):
                out = defaultdict(int)
                for k, x in power.items():
                    for dest, y in column(k):
                        out[dest] += x*y
                power = {k: x % prime for k, x in out.items() if x % prime}
        matrix = nmod_mat([[pow(e, i, prime) for e in levels] for i in range(len(levels))], prime)
        projected = matrix.solve(nmod_mat(moments[:-1], prime))
        terminal = nmod_mat([[pow(e, len(levels), prime) for e in levels]], prime)*projected
        if terminal != nmod_mat([moments[-1]], prime):
            raise ArithmeticError("The fourth-slot Casimir fails its terminal moment")
        pivots = []
        for row in data["additional_types"]:
            index = tuple(row["coordinate"]) == highest
            x = int(projected[levels.index(row["casimir"]), int(index)])
            expected = Fraction(row["coefficient"])
            if (tuple(row["coordinate"]) not in (highest, raw_key) or not x
                    or x != expected.numerator*pow(expected.denominator, -1, prime) % prime):
                raise ArithmeticError(("Failed projection", row["highest"], prime))
            pivots.append(x)
        receipts.append(dict(prime=prime, projected_coordinates=pivots))
    totals = [0, 0]
    for row in data["additional_types"]:
        w = tuple(row["highest"])
        if w in known:
            raise ArithmeticError("Repeated derivative type")
        known.add(w)
        for j, ch in enumerate(prior["channels"]):
            copies = tensor_multiplicity(w, (0, 0, 2, 1), tuple(ch["five"]))
            if copies != row["ghost_multiplicities"][j]:
                raise ArithmeticError("Independent ghost multiplicity differs")
            totals[j] += copies
    if totals != data["additional_rows"]:
        raise ArithmeticError("The row counts differ")
    return dict(packet_sha256=sha256(packet.read_bytes()).hexdigest(), casimir_moments=len(levels)+1,
                independent_modular_projections=receipts, additional_rows=totals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", required=True, type=Path)
    parser.add_argument("--packet", required=True, type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = check(args.repository.resolve(), args.packet)
    raw = (json.dumps(result, indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The independent nested-bracket receipt differs")
    print(result["additional_rows"])
