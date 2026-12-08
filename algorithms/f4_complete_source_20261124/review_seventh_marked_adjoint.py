"""Check the adjoint marked-source multiplicity, projected Cartan values and ghost contractions."""
import argparse
from collections import Counter, defaultdict
from functools import cache
import gzip
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

from flint import fmpq, fmpq_mat

from seventh_spectators import native_paths


HERE = Path(__file__).resolve().parent


def adjoint_square(colour, pairs):
    weights = Counter(tuple(a+b for a,b in zip(colour.weights[i], colour.weights[j], strict=True))
                      for i,j in pairs(range(52), 2))
    for root in colour.positive:
        before = weights.copy()
        for w, count in before.items():
            lower = tuple(a-b for a,b in zip(w, colour.weights[root], strict=True))
            weights[lower] -= count
        weights = Counter({w:v for w,v in weights.items() if v})
    labels = {}
    for w, count in weights.items():
        highest = []
        for e, f in zip(colour.data['raising'], colour.data['lowering'], strict=True):
            coroot = colour.br[e][f]
            numerator = 2*sum(w[i]*v for i,v in coroot.items())
            denominator = sum(colour.weights[e][i]*v for i,v in coroot.items())
            q, r = divmod(numerator, denominator)
            if r:
                raise ArithmeticError('Nonintegral Dynkin label')
            highest.append(q)
        if min(highest) >= 0:
            labels[tuple(highest)] = count
    return labels


def projected_values(c, receipt):
    hs = receipt['cartan_triple']
    metric = lambda i,j: c.metric.get((i,j), 0)
    gram = fmpq_mat([[metric(i,j) for j in hs] for i in hs])
    cofactor = gram.det()*gram.inv()

    @cache
    def evaluate(i, j):
        # det(G) tr(G^{-1} dG). Invariance moves the outer adjoint
        # onto the other Cartan argument and supplies the minus sign.
        return -2*sum(cofactor[r,s]*v*w*metric(k,l)
                      for r,h in enumerate(hs) for s,t in enumerate(hs)
                      for k,v in c.br[j][h].items() for l,w in c.br[i][t].items())

    @cache
    def action(root, pair):
        i,j = pair
        terms = Counter({(k,j):v for k,v in c.br[root][i].items()})
        terms.update({(i,k):v for k,v in c.br[root][j].items()})
        return terms

    def shifted(vector, eigen):
        result = defaultdict(fmpq, {t:-eigen*x for t,x in vector.items()})
        for pair, coefficient in vector.items():
            for (i,j), inverse in c.inverse.items():
                for mid, x in action(j,pair).items():
                    for target,y in action(i,mid).items():
                        result[target] += coefficient*inverse*x*y
        return {k:v for k,v in result.items() if v}

    values = []
    for test in receipt['cartan_tests']:
        row = []
        for eigen in (0,26,40):
            vector = {tuple(test): fmpq(1)}
            scale = 1
            for other in (0,26,40):
                if other != eigen:
                    vector = shifted(vector, other)
                    scale *= eigen-other
            row.append(sum(x*evaluate(*pair) for pair,x in vector.items())/scale)
        values.append(row)
    if [[str(x) for x in row] for row in values] != receipt['scalar_projections']:
        raise ArithmeticError('The ordered-tensor Casimir with the Gram cofactor gives different values')
    return str(values[0][0]*values[1][1]-values[0][1]*values[1][0])


def check_rows(c, square, data):
    from colour import prepend, wedge
    highs = c.high[5]
    mirror = [(int(i), fmpq(v)) for i,v in c.data['longest_weyl']]
    phases = [1,1]
    for i, word in enumerate(highs):
        for k, (_,s) in enumerate(mirror):
            if word >> k & 1:
                phases[i] *= s
    high_four, sign = wedge(data['high_four'])
    if not sign or high_four != c.high[4][0]:
        raise ValueError('Unexpected four-ghost word')
    highest = {c.weight(word):(i,word) for i,word in enumerate(highs)}
    computed = [[], []]
    for group in square['types']:
        coeffs, = group['rational_kernel']
        seeds = defaultdict(lambda: defaultdict(fmpq))
        for coeff, column in zip(coeffs, square['columns'][group['start']:group['stop']], strict=True):
            i,j = column['ghosts']
            for a,b,val in column['seed']:
                seeds[i,j][a,b] += coeff*val*c.low_sign[5,j]
                if i != j:
                    (p,s),(q,t) = mirror[a],mirror[b]
                    seeds[j,i][p,q] += coeff*val*c.low_sign[5,i]*s*t*phases[j]/phases[i]
        for j in range(2):
            low, sign = wedge(data['low_fives'][j])
            if not sign or low != c.low[5,j] or any(c.act(f,low) for _,f,_ in c.roots):
                raise ArithmeticError('The second ghost is not the stated lowest vector')
            # Evaluate directly against an ordered pair. Transfer the lowering
            # operator to each test argument using invariance of the metric.
            @cache
            def entry(word, a, b):
                weight = c.weight(word)
                if weight in highest:
                    i, head = highest[weight]
                    if head != word:
                        return 0
                    return sum(x*(c.metric.get((k,a),0)*c.metric.get((l,b),0)
                                  + c.metric.get((k,b),0)*c.metric.get((l,a),0))
                               for (k,l),x in seeds[i,j].items())/fmpq(2)
                shift = tuple(x+y for x,y in zip(weight,c.rho2,strict=True))
                denominator = 90-c.scalar_product(weight,shift)
                if denominator <= 0:
                    return 0
                total = fmpq(0)
                for e,f,metric in c.roots:
                    for raised, v in c.act(e,word).items():
                        left = sum(x*entry(raised,k,b) for k,x in c.br[f][a].items())
                        right = sum(x*entry(raised,a,k) for k,x in c.br[f][b].items())
                        total += v*metric*(left+right)
                return -2*total/denominator
            external = data['external_colours'][j]
            target = tuple(-x-y for x,y in zip(c.weight(high_four),c.weight(low),strict=True))
            if [i for i,w in enumerate(c.weights) if w == target] != [external]:
                raise ArithmeticError('The external adjoint weight is not isolated')
            value = fmpq(0)
            for (p,q),g in c.inverse.items():
                word,sgn = prepend(p,high_four)
                if sgn:
                    value += g*sgn*entry(word,q,external)
            computed[j].append(str(value))
            entry.cache_clear()
    if computed != data['ghost_rows']:
        raise ArithmeticError('The six exact transposed ghost contractions differ')
    return computed


def check(repository):
    native_paths(repository)
    from colour import Colour
    c = Colour()
    path = HERE/'data/seventh-mixed/marked-adjoint.json'
    receipt = json.loads(path.read_bytes())
    square = HERE/'data/seventh-mixed/square.json.gz'
    inventory = HERE/'seventh_ward_complete_inventory.json'
    for source in (square, inventory):
        if sha256(source.read_bytes()).hexdigest() != receipt['input_sha256'][source.name]:
            raise ValueError('The Ward inputs have changed')
    symmetric = adjoint_square(c, combinations_with_replacement)
    exterior = adjoint_square(c, combinations)
    if set(symmetric) != set(map(tuple, receipt['scalar_types'])) or any(v != 1 for v in symmetric.values()):
        raise ArithmeticError('The symmetric-square character differs')
    six = {tuple(r['scalar_colour_dynkin_labels']):r['remaining_scalar_copies']
           for r in json.loads(inventory.read_bytes())['scalar_colour_types']}
    if set(exterior) & set(six) or any(six[w] != 1 for w in symmetric):
        raise ArithmeticError('Unexpected six-scalar multiplicity')
    spectator_path = HERE/'data/seventh-spectators/character.json'
    five = {tuple(r['highest']):r['quotient'] for r in json.loads(spectator_path.read_bytes())['scalar_irreps']}
    marked = sum(m*five.get(w,0) for character in (symmetric, exterior) for w,m in character.items())
    minor = projected_values(c,receipt)
    if marked != 1 or not fmpq(minor) or minor != receipt['cartan_minor']:
        raise ArithmeticError('The marked adjoint multiplicity or the Cartan minor differs')
    rows = check_rows(c,json.loads(gzip.decompress(square.read_bytes())),receipt)
    matrix = fmpq_mat([[fmpq(x) for x in row] for row in rows])
    if matrix.rank() != receipt['marked_adjoint_rank'] or matrix.ncols()-matrix.rank() != receipt['remaining_among_three_mixed_lines']:
        raise ArithmeticError('The marked equation has a different rank')
    return dict(receipt_sha256=sha256(path.read_bytes()).hexdigest(),
                spectator_sha256=sha256(spectator_path.read_bytes()).hexdigest(),
                symmetric_square=[[w,n] for w,n in sorted(symmetric.items())],
                exterior_square=[[w,n] for w,n in sorted(exterior.items())],
                marked_adjoint_multiplicity=marked,cartan_minor=minor,
                exact_ghost_entries_checked=matrix.nrows()*matrix.ncols(),rank=matrix.rank())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repository', type=Path, required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out', type=Path)
    mode.add_argument('--verify', type=Path)
    args = parser.parse_args()
    result = check(args.repository.resolve())
    raw = (json.dumps(result, indent=2)+'\n').encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError('The marked-source review differs')
    print(result['marked_adjoint_multiplicity'], result['cartan_minor'], result['rank'])
