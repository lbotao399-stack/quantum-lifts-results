"""Certify further independent marked derivatives from a nested six-scalar bracket."""
import argparse
from collections import defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
import json
from math import prod
from pathlib import Path
import sys

from flint import fmpq, fmpq_mat

from seventh_bracket_derivatives import PERMUTATIONS
from seventh_spectators import native_paths


def derivative(colour):
    from colour import wedge
    cartan, mark, direction = (0, 1, 2), 0, 5
    out = defaultdict(int)
    for (i, j, k), first in PERMUTATIONS:
        if i == mark:
            bracket = colour.br[direction][cartan[j]]
        elif j == mark:
            bracket = colour.br[cartan[i]][direction]
        else:
            continue
        for (l, m, n), second in PERMUTATIONS:
            right, t = wedge((cartan[m], cartan[n]))
            for middle, x in bracket.items():
                for dest, y in colour.br[cartan[l]][middle].items():
                    left, s = wedge((dest, cartan[k]))
                    out[left, right] += first*second*s*t*x*y
    return {k: x for k, x in out.items() if x}


def casimir_action(colour):
    metric = [(i, j, int(2*g)) for (i, j), g in colour.inverse.items()]
    if any(g != 2*colour.inverse[i, j] for i, j, g in metric):
        raise ArithmeticError("The scaled inverse metric is not integral")

    @cache
    def column(pair):
        # Both exterior factors belong to the 1274 of Casimir 36.
        out = defaultdict(int, {pair: 72})
        left, right = pair
        for i, j, g in metric:
            for a, x in colour.act(i, left).items():
                for b, y in colour.act(j, right).items():
                    out[a, b] += g*x*y
        return [(k, v) for k, v in out.items() if v]

    def apply(vector):
        out = defaultdict(int)
        for term, v in vector.items():
            for dest, coefficient in column(term):
                out[dest] += v*coefficient
        return {k: x for k, x in out.items() if x}
    return apply


def raised_coordinate(colour, target):
    from colour import items
    identity = fmpq_mat([[int(i == j) for j in range(52)] for i in range(52)])
    zero = fmpq_mat(52, 52)
    group = identity
    for root in colour.positive:
        action = fmpq_mat([[(root+1)*colour.br[root][j].get(i, 0) for j in range(52)]
                           for i in range(52)])
        term = identity
        exponential = identity
        for power in range(1, 53):
            term = term*action/power
            if term == zero:
                break
            exponential = exponential+term
        else:
            raise ArithmeticError("A positive-root generator is not nilpotent")
        group = exponential*group

    @cache
    def minor(rows, source):
        a, b = rows
        i, j = items(source)
        return group[a, i]*group[b, j]-group[b, i]*group[a, j]

    @cache
    def coefficient(term):
        return minor(target[:2], term[0])*minor(target[2:], term[1])
    return coefficient


def run(repository):
    page = native_paths(repository)
    sys.path.insert(0, str(page.parent/"focused_powers"))
    from colour import Colour, items, wedge
    from dotted_filtration import GRAM2, casimir2, dot
    from intermediate_rank import RHO, positive_roots, shifted, tensor_multiplicity
    from seventh_scalar_ward import schur_decomposition

    c = Colour()
    v = derivative(c)
    for pair in v:
        for mask in pair:
            i, j = items(mask)
            if c.br[i][j]:
                raise ArithmeticError("The native derivative has a noncommuting exterior factor")
    exterior = (0, 1, 0, 0)
    spectrum = defaultdict(list)
    for w in schur_decomposition((2, 2, 2)):
        if tensor_multiplicity(exterior, exterior, w):
            energy = Fraction(casimir2(w), 2)
            if energy.denominator != 1:
                raise ArithmeticError("Invalid native Casimir")
            spectrum[int(energy)].append(w)
    energies = sorted(spectrum)
    raw_test = (0, 1, 0, 5)
    raised_test = (19, 20, 46, 47)
    weight = [sum(c.weights[i][j] for i in raised_test) for j in range(4)]
    labels = []
    for e, f in zip(c.data["raising"], c.data["lowering"], strict=True):
        h = c.br[e][f]
        labels.append(Fraction(2*sum(weight[k]*x for k, x in h.items()),
                               sum(c.weights[e][k]*x for k, x in h.items())))
    highest = (0, 0, 0, 4)
    if tuple(labels) != highest or highest not in spectrum[60]:
        raise ArithmeticError("The transformed coordinate has the wrong highest weight")
    raw_key = (wedge(raw_test[:2])[0], wedge(raw_test[2:])[0])
    raised = raised_coordinate(c, raised_test)
    apply = casimir_action(c)
    moments = []
    for _ in range(len(energies)+1):
        moments.append([v.get(raw_key, 0), sum(x*raised(k) for k, x in v.items())])
        if len(moments) <= len(energies):
            v = apply(v)
    vandermonde = fmpq_mat([[e**i for e in energies] for i in range(len(energies))])
    projected = vandermonde.solve(fmpq_mat(moments[:-1]))
    if fmpq_mat([[e**len(energies) for e in energies]])*projected != fmpq_mat([moments[-1]]):
        raise ArithmeticError("The two moment sequences fail the character polynomial")
    earlier_path = Path(__file__).parent/"data/seventh-spectators/bracket-derivatives.json"
    earlier = json.loads(earlier_path.read_bytes())
    previous = {tuple(row["highest"]) for row in earlier["types"] if row["additional_copies"]}
    roots = [tuple(dot(v, root) for v in GRAM2) for root, _ in positive_roots()]
    new = []
    for i, energy in enumerate(energies):
        types = spectrum[energy]
        if len(types) == 1:
            w, = types
            coefficient = projected[i, 0]
            test = raw_test
        elif energy == 60:
            w, coefficient, test = highest, projected[i, 1], raised_test
        else:
            continue
        if w in previous or not coefficient:
            continue
        dimension = prod(Fraction(dot(shifted(w), root), dot(RHO, root)) for root in roots)
        if dimension.denominator != 1:
            raise ArithmeticError("Nonintegral dimension")
        ghost = [tensor_multiplicity((0, 0, 2, 1), tuple(ch["five"]), w) for ch in earlier["channels"]]
        new.append(dict(highest=w, dimension=int(dimension), casimir=energy, coordinate=test,
                        coefficient=str(coefficient), ghost_multiplicities=ghost))
    added = [sum(row["ghost_multiplicities"][j] for row in new) for j in range(2)]
    bounds = [ch["remaining_upper"]-n for ch, n in zip(earlier["channels"], added, strict=True)]
    return dict(previous_sha256=sha256(earlier_path.read_bytes()).hexdigest(),
                native_derivative=[[*items(a), *items(b), x] for (a, b), x in derivative(c).items()],
                casimir_spectrum={str(e): sorted(spectrum[e]) for e in energies},
                positive_root_order=list(c.positive), additional_types=new,
                additional_rank_lower=sum(row["dimension"] for row in new),
                additional_rows=added, remaining_row_upper_bounds=bounds)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", required=True, type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = run(args.repository.resolve())
    raw = (json.dumps(result, indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The nested-bracket derivative certificate differs")
    print(result["additional_rank_lower"], result["additional_rows"], result["remaining_row_upper_bounds"])
