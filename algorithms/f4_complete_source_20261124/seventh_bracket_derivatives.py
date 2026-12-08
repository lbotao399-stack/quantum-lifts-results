"""Measure total derivatives of six-scalar brackets after the five-spectator quotient."""
import argparse
from collections import defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import permutations
import json
from math import prod
from pathlib import Path
import sys

from flint import fmpq

from seventh_spectators import native_paths


HERE = Path(__file__).resolve().parent
PERMUTATIONS = [(s, (-1)**sum(x > y for i, x in enumerate(s) for y in s[i+1:]))
                for s in permutations(range(3))]


def wedge_term(out, first, left, right, value):
    if left < right:
        out[first, left, right] += value
    elif right < left:
        out[first, right, left] -= value


def differentiated_bracket(colour, cartan, mark, direction):
    """Differentiate just the bracket. The unvaried triple commutes."""
    out = defaultdict(int)
    for (i, j, k), sign in PERMUTATIONS:
        if i == mark:
            bracket = colour.br[direction][cartan[j]]
        elif j == mark:
            bracket = colour.br[cartan[i]][direction]
        else:
            continue
        for (l, m, n), other in PERMUTATIONS:
            factor = sign * other * colour.metric.get((cartan[k], cartan[l]), 0)
            for first, coefficient in bracket.items():
                wedge_term(out, first, cartan[m], cartan[n], factor * coefficient)
    return {term: x for term, x in out.items() if x}


def tensor_casimir(colour, value_on_factors):
    inverse = defaultdict(list)
    for (i, j), coefficient in colour.inverse.items():
        inverse[i].append((j, coefficient))

    @cache
    def cross(term):
        first, left, right = term
        out = defaultdict(fmpq)
        for i in range(52):
            for moved, x in colour.br[i][first].items():
                for j, metric in inverse[i]:
                    for dest, y in colour.br[j][left].items():
                        wedge_term(out, moved, dest, right, 2*metric*x*y)
                    for dest, y in colour.br[j][right].items():
                        wedge_term(out, moved, left, dest, 2*metric*x*y)
        return {k: x for k, x in out.items() if x}

    def shifted(vector, eigenvalue):
        out = defaultdict(fmpq)
        for term, x in vector.items():
            out[term] += (value_on_factors-eigenvalue)*x
            for key, y in cross(term).items():
                out[key] += x*y
        return {k: x for k, x in out.items() if x}
    return shifted


def calculate(repository):
    page = native_paths(repository)
    sys.path.insert(0, str(page.parent/"focused_powers"))
    from colour import Colour
    from dotted_filtration import GRAM2, casimir2, dot
    from f4_singlet_characters import multiply
    from intermediate_rank import RHO, positive_roots, shifted, tensor_multiplicity
    from seventh_scalar_ward import schur_decomposition

    colour = Colour()
    cartan, mark, direction = (0, 1, 2), 0, 5
    if any(colour.br[i][j] for i in cartan for j in cartan):
        raise ArithmeticError("The three scalar spectators must commute")
    evaluation = differentiated_bracket(colour, cartan, mark, direction)
    # The two Cartan factors wedge to a vector in the kernel of the adjoint bracket.
    adjoint = (1, 0, 0, 0)
    exterior = (0, 1, 0, 0)
    if schur_decomposition((1, 1)) != {adjoint: 1, exterior: 1}:
        raise ArithmeticError("Unexpected exterior square of the adjoint")
    types = {w: m for w, m in multiply("F4", exterior, 1) if m}
    eigen = {w: Fraction(casimir2(w), 2) for w in types}
    if (any(m != 1 for m in types.values()) or len(set(eigen.values())) != len(types)
            or any(x.denominator != 1 for x in eigen.values())):
        raise ArithmeticError("The summands must have distinct integral Casimir values")
    spectrum = {w: int(x) for w, x in eigen.items()}
    casimir = tensor_casimir(colour, spectrum[adjoint]+spectrum[exterior])
    roots = [tuple(dot(v, root) for v in GRAM2) for root, _ in positive_roots()]

    def dimension(w):
        d = prod(Fraction(dot(shifted(w), root), dot(RHO, root)) for root in roots)
        if d.denominator != 1:
            raise ArithmeticError("Nonintegral Weyl dimension")
        return int(d)

    terminal = schur_decomposition((2, 2, 2))
    if terminal.get(adjoint, 0):
        raise ArithmeticError("The six-scalar flavour singlet has an adjoint copy")
    source = HERE/"data/seventh-spectators/character.json"
    spectators = json.loads(source.read_bytes())
    channels = spectators["ghost_channels"]
    six = HERE/"seventh_ward_complete_inventory.json"
    unmarked = {tuple(row["scalar_colour_dynkin_labels"]): row["remaining_scalar_copies"]
                for row in json.loads(six.read_bytes())["scalar_colour_types"]}
    marked = defaultdict(int)
    for row in spectators["scalar_irreps"]:
        for w, m in multiply("F4", tuple(row["highest"]), 1):
            marked[w] += row["quotient"]*m
    if any(marked[w] < n for w, n in unmarked.items()):
        raise ArithmeticError("Erasing the scalar mark lost an unmarked component")
    exhausted = [
        dict(highest=w, copies=n,
             ghost_multiplicities=[tensor_multiplicity(tuple(ch["four"]), tuple(ch["five"]), w)
                                   for ch in channels])
        for w, n in sorted(marked.items()) if n and n == unmarked.get(w, 0)]
    sums = defaultdict(fmpq)
    rows = []
    for w, energy in sorted(spectrum.items(), key=lambda item: item[1]):
        vector = evaluation
        denominator = 1
        for other in spectrum.values():
            if other != energy:
                vector = casimir(vector, other)
                denominator *= energy-other
        projected = {k: x/denominator for k, x in vector.items()}
        if casimir(projected, energy) or bool(projected) != (w != adjoint):
            raise ArithmeticError(("Unexpected Casimir projection of the derivative", w))
        for k, x in projected.items():
            sums[k] += x
        pivot = min(projected) if projected else None
        ghost = [tensor_multiplicity(tuple(ch["four"]), tuple(ch["five"]), w) for ch in channels]
        rows.append(dict(highest=w, dimension=dimension(w), casimir=energy,
                         terminal_copies=terminal.get(w, 0), pivot=pivot,
                         coefficient=str(projected[pivot]) if pivot else "0",
                         additional_copies=int(bool(projected)), ghost_multiplicities=ghost))
    if {k: x for k, x in sums.items() if x} != evaluation:
        raise ArithmeticError("The projectors do not reconstruct the native derivative")
    rank = sum(row["dimension"]*row["additional_copies"] for row in rows)
    source_dimension = dimension(adjoint)*dimension(exterior)
    if sum(row["dimension"] for row in rows) != source_dimension or rank+dimension(adjoint) != source_dimension:
        raise ArithmeticError("The constructed family fails its dimension check")
    bounds = []
    for j, ch in enumerate(channels):
        extra = sum(row["ghost_multiplicities"][j]*row["additional_copies"] for row in rows)
        bounds.append(dict(five=ch["five"], previous_derivative_lower=ch["total_derivative_lower"],
                           additional=extra, derivative_lower=ch["total_derivative_lower"]+extra,
                           remaining_upper=ch["remaining_upper"]-extra))
    return dict(spectator_character_sha256=sha256(source.read_bytes()).hexdigest(),
                six_scalar_character_sha256=sha256(six.read_bytes()).hexdigest(),
                cartan=cartan, varied_slot=mark, variation=direction,
                derivative=[[list(k), v] for k, v in sorted(evaluation.items())],
                types=rows, family_dimension=source_dimension, derivative_rank=rank,
                derivative_nullity=source_dimension-rank, channels=bounds,
                marked_types_exhausted_by_unmarked_derivatives=exhausted)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", required=True, type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve())
    raw = (json.dumps(result, indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The marked-bracket derivative calculation differs")
    print(result["derivative_rank"], [r["remaining_upper"] for r in result["channels"]])
