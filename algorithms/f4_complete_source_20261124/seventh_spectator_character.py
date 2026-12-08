"""Recover the F4 character of the five-scalar quotient and pair it with the marked scalar and nine ghosts."""
import argparse
from collections import Counter
from fractions import Fraction
import json
from math import prod
from pathlib import Path
import sys

from seventh_spectators import DEGREES, native_paths


def run(repository, folder, direct):
    page = native_paths(repository)
    focused = page.parent / "focused_powers"
    sys.path.insert(0, str(focused))
    from colour import Colour
    from dotted_filtration import GRAM2, dot
    from f4_singlet_characters import CARTAN, multiply, reflect
    from intermediate_rank import RHO, orbit, positive_roots, pure_current, shifted, tensor_multiplicity
    from seventh_scalar_ward import schur_decomposition, source_dimension

    native = Colour()
    coroots = []
    for e, f in zip(native.data["raising"], native.data["lowering"]):
        bracket = native.br[e][f]
        pairing = sum(native.weights[e][i]*v for i, v in bracket.items())
        coroots.append(tuple(Fraction(2*bracket.get(i, 0), pairing) for i in range(4)))

    def dynkin(weight):
        values = [sum(a*b for a, b in zip(weight, h)) for h in coroots]
        if any(v.denominator != 1 for v in values):
            raise ArithmeticError("Nonintegral Dynkin coordinate")
        return tuple(map(int, values))

    if tuple(dynkin(native.weights[e]) for e in native.data["raising"]) != CARTAN["F4"]:
        raise ArithmeticError("Native colours and character basis disagree")
    shapes = schur_decomposition((2,2,1))
    if direct["prime"] != 1000003:
        raise ValueError("The Young rank packet uses a different prime")
    direct_ranks = {tuple(row["weight"]): row for row in direct["blocks"]}
    historical = json.loads((page / "mixed_221.json").read_bytes())
    if len(direct_ranks) != len(direct["blocks"]) or set(direct_ranks) != {
            tuple(r["weight"]) for r in historical["blocks"]}:
        raise ValueError("Incomplete direct Young projection")
    spectrum, seen = {}, set()
    records = (json.loads(folder.read_bytes()) if folder.is_file() else
               (json.loads(packet.read_bytes()) for packet in sorted(folder.glob("*.json"))))
    for record in records:
        w = tuple(record["weight"])
        h = dynkin(w)
        if min(h) < 0 or w in seen or record["degrees"] != list(map(list, DEGREES)):
            raise ValueError("The native orbit or scalar multiplicities changed")
        seen.add(w)
        raw = record["ranks"]
        if any(v["columns"] != v["known_cycle_rank_lower"] + v["classical_rank_lower"] for v in raw):
            raise ArithmeticError("Uncertified scalar-bracket rank")
        rank = sum(sign*r["classical_rank_lower"] for sign, r in zip((1,-1,-1,1),raw,strict=True))
        projected = direct_ranks[w]
        if (not 0 <= rank <= min(projected["rows"], projected["columns"])
                or rank != projected["integral_image_rank_lower"] or record["orbit"] != projected["orbit"]):
            raise ArithmeticError(("Young projection and flavour alternation disagree", w))
        points, todo = {h}, [h]
        while todo:
            current = todo.pop()
            for mirror in enumerate(CARTAN["F4"]):
                image = reflect(current, mirror)
                if image not in points:
                    points.add(image)
                    todo.append(image)
        if len(points) != record["orbit"] or points.intersection(spectrum):
            raise ArithmeticError("Distinct native Weyl orbits are required")
        spectrum.update(dict.fromkeys(points, rank))
    if seen != set(direct_ranks):
        raise ValueError("Missing a scalar-bracket weight")
    def copies(w):
        return sum(sign*spectrum.get(tuple(x+1-y for x, y in zip(w, v)), 0)
                   for v, sign in orbit(RHO).items())
    image = {w: copies(w) for w in shapes}
    quotient = {w: n-image[w] for w, n in shapes.items()}
    if min(image.values()) < 0 or min(quotient.values()) < 0:
        raise ArithmeticError("Invalid colour decomposition")
    roots = [tuple(dot(v, root) for v in GRAM2) for root, _ in positive_roots()]
    def dimension(w):
        d = prod(Fraction(dot(shifted(w), v), dot(RHO, v)) for v in roots)
        if d.denominator != 1:
            raise ArithmeticError("Nonintegral Weyl dimension")
        return int(d)
    def size(character):
        return sum(n*dimension(w) for w, n in character.items())
    if size(shapes) != source_dimension((2,2,1), 52) or size(image) != sum(spectrum.values()):
        raise ArithmeticError("The colour character omits weights")
    def marked(character):
        result = Counter()
        for w, n in character.items():
            for h, mult in multiply("F4",w,1):
                result[h] += mult*n
        if size(result) != 52*size(character):
            raise ArithmeticError("Tensoring with the marked adjoint lost colours")
        return result
    full, reduced = marked(shapes), marked(quotient)
    six = {tuple(w): n for w,n in json.loads((focused/"seventh-scalar-ward.json").read_bytes())["scalar_quotient"]}
    if any(reduced[w] < n for w, n in six.items()):
        raise ArithmeticError("Erasing the mark fails the scalar quotient test")
    ghost4, = pure_current(4,0)
    tests = []
    for ghost5 in sorted(pure_current(5,0)):
        def pair(character):
            return sum(n*tensor_multiplicity(ghost4,ghost5,w) for w,n in character.items() if n)
        initial, after, total_derivative = map(pair,(full,reduced,six))
        tests.append(dict(four=ghost4, five=ghost5, raw_scalar=initial, spectator_quotient=after,
                          total_derivative_lower=total_derivative, remaining_upper=after-total_derivative))
    return dict(orbit_count=len(seen), scalar_dimension=size(shapes), bracket_rank=size(image),
                spectator_dimension=size(quotient), marked_dimension=size(reduced),
                scalar_irreps=[dict(highest=w, full=shapes[w], brackets=image[w], quotient=quotient[w])
                               for w in sorted(shapes)],
                ghost_channels=tests)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repository","blocks","direct","out"):
        parser.add_argument("--"+name, required=True, type=Path)
    args = parser.parse_args()
    answer = run(args.repository.resolve(), args.blocks, json.loads(args.direct.read_bytes()))
    args.out.write_text(json.dumps(answer,indent=2)+"\n")
