"""Resolve dotted-spin singlets inside three certified rational mixed Ward kernels."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import json
from math import gcd, lcm, prod
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from flint import fmpq, fmpz_mat

from seventh_extremal_kernel import certified_kernel, native_descent
from seventh_minimal_scalar import CARTAN_POWERS, MinimalPower, matrices
from seventh_mixed_dual import minimal_weyl
from seventh_spectators import native_paths
from seventh_transpose_rows import transpose_rows
from seventh_ward_polynomial import extremal_vectors, write_operators


def spin_pairs(high, low):
    """Move a minus ghost to the plus wedge and check the full ten-letter exterior sign."""
    from colour import items, prepend

    terms = []
    for slot, root in enumerate(items(low)):
        plus, sign = prepend(root, high)
        if sign:
            terms.append((plus, low ^ (1 << root), (-1)**slot*sign))
    original = [*items(high), *(52+r for r in items(low))]
    literal = Counter()
    for k, letter in enumerate(original):
        if letter < 52:
            continue
        word = original.copy()
        word[k] -= 52
        if len(set(word)) != len(word):
            continue
        parity = sum(x > y for j, x in enumerate(word) for y in word[j+1:])
        plus = sum(1 << x for x in word if x < 52)
        minus = sum(1 << (x-52) for x in word if x >= 52)
        literal[plus, minus] += (-1)**parity
    if dict(literal) != {(p, m): s for p, m, s in terms}:
        raise ArithmeticError("Literal ten-ghost exterior action differs")
    return terms


def witness(c, harmonic, power, data, vectors, terms, word):
    row = []
    for vector in vectors:
        model = native_descent(c, harmonic, power, data["columns"], vector)
        value = fmpq(0)
        for u, v, sign in terms:
            for i in range(2):
                for j in range(2):
                    value += sign*model.upper_vector(i, j, u, v).get(word, 0)
            model.upper_vector.cache_clear()
        model.lower_vector.cache_clear()
        row.append(value)
    if not any(row):
        raise ArithmeticError("The spin witness vanishes")
    return row


def modular_witness(c, minimal, data, vectors, terms, word, prime):
    from colour import items

    rep = matrices(minimal)
    weights, mirror = minimal_weyl(c, rep)
    actions = [[{int(i): int(matrix[i,j]) for i in np.flatnonzero(matrix[:,j])}
                for j in range(26)] for matrix in rep]
    phase = [prod(Fraction(c.data["longest_weyl"][k][1]) for k in items(h)) for h in c.high[5]]
    base = defaultdict(lambda: np.zeros(len(vectors), dtype=np.int64))

    def mod(x):
        return int(x.numerator)*pow(int(x.denominator), -1, prime) % prime

    for k, column in enumerate(data["columns"]):
        direction = np.array([row[k] % prime for row in vectors], dtype=np.int64)
        i, j = column["ghosts"]
        for *indices, value in column["seed"]:
            t = tuple(indices)
            base[i,j,t] += direction*mod(c.low_sign[5,j]*value)
            if i != j:
                other = tuple(sorted(mirror[q][0] for q in t))
                value *= prod(mirror[q][1] for q in t)
                base[j,i,other] += direction*mod(c.low_sign[5,i]*phase[j]*value/phase[i])
    for entry in base.values():
        entry %= prime
    return transpose_rows(c, prime, len(word), weights, actions, base, mod, terms, [word])[word].tolist()


def check(repository, minimal, engine):
    page = native_paths(repository)
    sys.path.insert(0, str(page.parent / "eight_albert_review"))
    from colour import Colour
    from first_page_tower import Harmonics

    c = Colour()
    harmonic = Harmonics(c)
    high, = harmonic.high[4]
    tests = []
    for j in range(len(harmonic.high[6])):
        low = harmonic.low[6, j]
        weight = tuple(x+y for x, y in zip(c.weight(high), c.weight(low)))
        tests.append((j, weight, spin_pairs(high, low)))
    directory = Path(__file__).resolve().parent/"data/seventh-mixed"
    results = []
    for name in ("minimal-fifth", "minimal-sixth", "sextic-0013"):
        data, vectors, minor = certified_kernel(directory/(name+".json.gz"), directory/(name+"-minor.json"))
        power = MinimalPower(minimal, c, CARTAN_POWERS[data["scalar"]])
        dimension = len(vectors)
        rows, witnesses = [], []
        if name == "minimal-fifth":
            word = (0, 5, 7, 8, 18)
            row = witness(c, harmonic, power, data, vectors, tests[0][2], word)
            scale = lcm(*(int(x.denominator) for x in row))
            rows.append([int(scale*x) for x in row])
            prime = minor["prime"]
            residues = modular_witness(c, minimal, data, vectors, tests[0][2], word, prime)
            if residues != [x*pow(scale, -1, prime) % prime for x in rows[-1]] or not any(residues):
                raise ArithmeticError("The transposed spin row differs")
            witnesses.append(dict(six_ghost_factor=0, word=word, values=list(map(str, row)),
                                  prime=prime, independent_residues=residues))
        matrix = fmpz_mat(rows) if rows else fmpz_mat(0, dimension)
        basis, count = matrix.nullspace()
        combinations = []
        for j in range(count):
            vector = [int(basis[i, j]) for i in range(dimension)]
            divisor = gcd(*vector)*(1 if next(x for x in vector if x) > 0 else -1)
            combinations.append([v//divisor for v in vector])
        kernel = fmpz_mat(combinations)
        if kernel.rank() != count or count + matrix.rank() != dimension or not (matrix*kernel.transpose()).is_zero():
            raise ArithmeticError("Spin row and kernel dimensions differ")
        original_columns = (kernel*fmpz_mat(vectors)).tolist()
        seeds = extremal_vectors(data, original_columns, harmonic, power)
        expected = [(index, label, len(power.words(w))) for index in range(count) for label, w, _ in tests]
        with TemporaryDirectory() as folder:
            path = Path(folder)/"spin.txt"
            write_operators(path, c, power, seeds, tests)
            output = subprocess.check_output([engine, path], text=True)
        if sorted(tuple(map(int, row.split())) for row in output.splitlines()) != expected:
            raise ArithmeticError("Incomplete rational spin substitution")
        results.append(dict(packet_sha256=minor["packet_sha256"], weight=data["types"][0]["weight"],
                            mixed_nullity=dimension, spin_rank=matrix.rank(), singlets=count,
                            witnesses=witnesses, singlet_combinations=combinations,
                            six_ghost_labels=[list(harmonic.labels[6, j]) for j in range(len(tests))],
                            tested_coordinates_per_vector=[n for i, _, n in expected if i == 0],
                            nonzero_rational_residuals=0))
        power.act.cache_clear()
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("repository", "minimal", "engine"):
        parser.add_argument("--"+key, required=True, type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = check(args.repository.resolve(), args.minimal, args.engine.resolve())
    raw = (json.dumps(result, indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The dotted-spin certificate differs")
    print([(r["weight"], r["spin_rank"], r["singlets"]) for r in result])
