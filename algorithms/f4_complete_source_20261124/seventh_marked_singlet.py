"""Evaluate the differentiated-scalar split on the surviving scalar-singlet Ward line."""
import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import permutations
import json
from math import factorial, prod
from pathlib import Path

from flint import fmpq_mat

from seventh_spectators import native_paths


def calculate(repository):
    page = native_paths(repository)
    from colour import Colour, items, prepend

    colour = Colour()
    metric = colour.metric
    inverse = {key: Fraction(str(v)) for key, v in colour.inverse.items()}
    one = range(52)
    brackets = colour.br
    ward = json.loads((page.parent/'focused_powers/seventh-scalar-ward.json').read_bytes())
    ghost_kernel = ward['scalar_singlet_ghost_kernel']
    ward_rows = fmpq_mat(ward['scalar_singlet_mixed_ghost_rows'])
    if (ward_rows.rank() != 1 or ward_rows.ncols() != 2
            or any((ward_rows * fmpq_mat([[v] for v in ghost_kernel])).entries())):
        raise ArithmeticError('Invalid native ghost singlet')
    scalar = json.loads(Path(__file__).with_name('seventh_ward_complete_inventory.json').read_bytes())
    singlet, = [r for r in scalar['scalar_colour_types'] if r['scalar_colour_dynkin_labels'] == [0]*4]
    if (singlet['terminal_copies'],singlet['scalar_bracket_image_copies'],singlet['remaining_scalar_copies']) != (4,3,1):
        raise ArithmeticError('Invalid six-scalar singlet quotient')

    dims = []
    for h in colour.high[5]:
        shifted = tuple(2*w+r for w,r in zip(colour.weight(h),colour.rho2,strict=True))
        dimension = prod(colour.scalar_product(shifted,colour.weights[i]) /
                         colour.scalar_product(colour.rho2,colour.weights[i]) for i in colour.positive)
        if dimension.denominator != 1:
            raise ArithmeticError('Nonintegral ghost dimension')
        dims.append(int(dimension))
    # Native ordering of the two five-ghost modules and sign (-1)^(5*4/2).
    glueball = factorial(5)*sum(x*y for x,y in zip(ghost_kernel,dims,strict=True))
    if not glueball:
        raise ArithmeticError('The native covector has no spin-singlet component')

    high = colour.high[5][0]
    low = colour.low[5,0]
    root = items(high)[0]
    opposite = colour.opposite[root]
    four = high ^ (1 << root)
    eligible = []
    for i in one:
        built, sign = prepend(i,four)
        if sign and all(x+y == 0 for x,y in zip(colour.weight(built),colour.weight(low),strict=True)):
            eligible.append(i)
    if eligible != [root] or prepend(root,four)[0] != high:
        raise ArithmeticError('The differentiated ghost component is not isolated')
    high_low = fmpq_mat([[metric.get((i,j),0) for j in items(low)] for i in items(high)])
    ghost = int(high_low.det()) * ghost_kernel[0] * prepend(root,four)[1]
    if ghost != ghost_kernel[0]*colour.norm[5,0]*colour.low_sign[5,0]:
        raise ArithmeticError('Independent wedge and native extremal pairings differ')
    if [j for i,j in inverse if i == root] != [opposite]:
        raise ArithmeticError('The isolated ghost has several dual colours')

    # Recover the adjoint Casimir directly on every native colour.
    eigenvalues = []
    for k in one:
        value = defaultdict(Fraction)
        for (i,j),g in inverse.items():
            for l,x in brackets[j][k].items():
                for m,y in brackets[i][l].items():
                    value[m] += g*x*y
        if any(x for m,x in value.items() if m != k):
            raise ArithmeticError('The adjoint Casimir is not scalar')
        eigenvalues.append(value[k])
    if set(eigenvalues) != {18}:
        raise ArithmeticError('Unexpected adjoint Casimir')
    cartan = (0,1,2)
    gram = int(fmpq_mat([[metric.get((i,j),0) for j in cartan] for i in cartan]).det())
    trace_value = 6*gram*Fraction(18*metric[opposite,root],52)

    # Remove nonsinglets of the ordered pair of marked adjoint actions. Each
    # subtracted term lies in the image of the diagonal Casimir. Any invariant
    # functional kills it. Check all 52 invariance equations on the result.
    def diagonal(i, vec):
        moved = defaultdict(Fraction)
        for (a,b),v in vec.items():
            for k,x in brackets[i][a].items():
                moved[k,b] += v*x
            for k,x in brackets[i][b].items():
                moved[a,k] += v*x
        return {key:v for key,v in moved.items() if v}

    projected = {(opposite,root):Fraction(1)}
    for eigen in (18,26,36,40):
        total = defaultdict(Fraction)
        for (i,j),g in inverse.items():
            for pair,x in diagonal(i,diagonal(j,projected)).items():
                total[pair] += g*x
        projected = {key: projected.get(key,0) - total.get(key,Fraction(0))/eigen
                     for key in projected.keys() | total.keys()}
        projected = {key:v for key,v in projected.items() if v}
    if any(diagonal(i,projected) for i in one):
        raise ArithmeticError('The projected pair has a nonsinglet component')

    # Expand the Gram determinant as six signed pairings. Act on the same
    # marked occurrence twice and sum the six marks of the total derivative.
    direct = Fraction(0)
    for perm in permutations(cartan):
        sign = (-1)**sum(x>y for k,x in enumerate(perm) for y in perm[k+1:])
        slots = list(cartan) + list(perm)
        for mark in range(6):
            for (i,j),v in projected.items():
                for k,x in brackets[j][slots[mark]].items():
                    for m,y in brackets[i][k].items():
                        changed = slots.copy()
                        changed[mark] = m
                        direct += sign*v*x*y*prod(metric.get((changed[t],changed[t+3]),0) for t in range(3))
    if direct != trace_value or not direct:
        raise ArithmeticError('The marked split and invariant trace contraction disagree')
    squared = (direct*inverse[root,opposite]*ghost)**2
    if squared.denominator != 1:
        raise ArithmeticError('Expected an integral squared split component')
    return dict(native_ghost_weights=ghost_kernel,ghost_dimensions=dims,
                fifth_power_pairing=glueball,plus_four=list(items(four)),minus_five=list(items(low)),
                isolated_root=root,dual_root=opposite,ghost_extremal_pairing=ghost,
                cartan_colours=list(cartan),gram_determinant=gram,
                adjoint_casimir_all_colours=int(eigenvalues[0]),invariance_equations=52,
                invariant_marked_actions=[direct.numerator,direct.denominator],
                marked_split_component_squared=squared.numerator,rank_on_scalar_singlet_line=1)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repository',type=Path,required=True)
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument('--out',type=Path)
    output.add_argument('--verify',type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve())
    raw = (json.dumps(result,indent=2)+'\n').encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError('The marked-scalar component differs from its receipt')
    print(result['marked_split_component_squared'])
