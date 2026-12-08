"""Compute the differentiated-scalar equations for every marked adjoint copy."""
import argparse
from collections import defaultdict
from functools import cache
import gzip
from hashlib import sha256
from itertools import permutations
import json
from math import prod
from pathlib import Path
import sys

from flint import fmpq, fmpq_mat

from seventh_spectators import native_paths


HERE = Path(__file__).resolve().parent
EIGENVALUES = (0, 26, 40)


def gram_projections(colour):
    cartan = (0, 1, 2)
    metric = colour.metric

    @cache
    def gram(k, j):
        total = 0
        for order in permutations(cartan):
            sign = (-1)**sum(x > y for i, x in enumerate(order) for y in order[i+1:])
            slots = cartan + order
            for mark, entry in enumerate(slots):
                for mid, x in colour.br[j][entry].items():
                    for dest, y in colour.br[k][mid].items():
                        changed = (*slots[:mark], dest, *slots[mark+1:])
                        total += sign*x*y*prod(metric.get(p, 0) for p in zip(changed[:3], changed[3:]))
        return total

    rows = []
    for pair in ((0, 0), (3, 3)):
        row = []
        for eigen in EIGENVALUES:
            projected = {pair: 1}
            denominator = 1
            for other in EIGENVALUES:
                if eigen != other:
                    projected = colour.shifted(projected, other)
                    denominator *= eigen - other
            row.append(sum(x*gram(*key) for key, x in projected.items())/fmpq(denominator))
        if sum(row) or any(not v for v in row):
            raise ArithmeticError('Expected three nonzero Cartan projections whose sum vanishes')
        rows.append(row)
    determinant = rows[0][0]*rows[1][1] - rows[1][0]*rows[0][1]
    if not determinant:
        raise ArithmeticError('The two Cartan constraints are dependent')
    return rows, determinant


def ghost_rows(colour, harmonics, packet):
    from colour import prepend
    from first_page_tower import Mixed

    class SquareDescent(Mixed):
        def __init__(self):
            self.c, self.H, self.n = colour, harmonics, 5
            self.high_weight = {5: [colour.weight(word) for word in harmonics.high[5]]}
            self.low_weight = {5: [colour.weight(harmonics.low[5, j]) for j in range(2)]}
            self.vectors = {(i, j): defaultdict(int) for i in range(2) for j in range(2)}

        def add_action(self, out, root, vector, factor):
            for (col, pair), coefficient in vector.items():
                for place, i in enumerate(pair):
                    for j, x in colour.br[root][i].items():
                        dest = tuple(sorted((j, pair[1-place])))
                        key = (col, dest)
                        out[key] = out.get(key, 0) + factor*coefficient*x

    model = SquareDescent()
    for col, group in enumerate(packet['types']):
        kernel, = group['rational_kernel']
        for coeff, seed in zip(kernel, packet['columns'][group['start']:group['stop']], strict=True):
            i, j = seed['ghosts']
            for a, b, x in seed['seed']:
                model.vectors[i, j][col, (a, b)] += coeff*x
                if i != j:
                    (u, s), (v, t) = harmonics.mirror[a], harmonics.mirror[b]
                    scale = s*t*harmonics.phase[5, j]/harmonics.phase[5, i]
                    model.vectors[j, i][col, tuple(sorted((u, v)))] += coeff*x*scale

    high, = harmonics.high[4]
    rows = []
    tests = []
    for j in range(2):
        low = harmonics.low[5, j]
        weight = tuple(-x-y for x, y in zip(colour.weight(high), colour.weight(low), strict=True))
        external, = [r for r, w in enumerate(colour.weights) if w == weight]
        values = [fmpq(0) for _ in EIGENVALUES]
        for p in range(52):
            five, sign = prepend(p, high)
            if not sign:
                continue
            for i in range(2):
                for (col, (a, b)), x in model.upper_vector(i, j, five, low).items():
                    # Pair the symmetric product against the ordered marking. The
                    # inverse metric on the inserted ghost contracts one metric to delta.
                    pairing = (int(p == a)*colour.metric.get((b, external), 0)
                               + int(p == b)*colour.metric.get((a, external), 0))
                    values[col] += sign*x*fmpq(pairing, 2)
        tests.append(external)
        rows.append(values)
    return tests, rows


def calculate(repository):
    page = native_paths(repository)
    sys.path.insert(0, str(page.parent/'eight_albert_review'))
    from colour import Colour, items
    from first_page_tower import Harmonics

    square = HERE/'data/seventh-mixed/square.json.gz'
    inventory = HERE/'seventh_ward_complete_inventory.json'
    raw = square.read_bytes()
    packet = json.loads(gzip.decompress(raw))
    copies = {tuple(r['scalar_colour_dynkin_labels']): r['remaining_scalar_copies']
              for r in json.loads(inventory.read_bytes())['scalar_colour_types']}
    groups = packet['types']
    if (tuple(g['eigenvalue'] for g in groups) != EIGENVALUES
            or any(copies[tuple(g['weight'])] != 1 or g['free'] != 1 for g in groups)
            or any(copies.get(label, 0) for label in ((1, 0, 0, 0), (0, 1, 0, 0)))):
        raise ArithmeticError('The scalar quotient or the mixed-ghost multiplicities differ')
    colour = Colour()
    harmonics = Harmonics(colour)
    projections, minor = gram_projections(colour)
    external, rows = ghost_rows(colour, harmonics, packet)
    rank = fmpq_mat(rows).rank()
    if rank != 1 or any(not x for row in rows for x in row):
        raise ArithmeticError('The three mixed lines have a different marked rank')
    return dict(input_sha256={square.name: sha256(raw).hexdigest(),
                              inventory.name: sha256(inventory.read_bytes()).hexdigest()},
                scalar_types=[g['weight'] for g in groups], scalar_casimirs=list(EIGENVALUES),
                cartan_triple=[0, 1, 2], cartan_tests=[[0, 0], [3, 3]],
                scalar_projections=[[str(x) for x in row] for row in projections],
                cartan_minor=str(minor), marked_colour_maps_after_scalar_brackets=1,
                high_four=list(items(harmonics.high[4][0])),
                low_fives=[list(items(harmonics.low[5, j])) for j in range(2)],
                external_colours=external, ghost_rows=[[str(x) for x in row] for row in rows],
                marked_adjoint_rank=rank, remaining_among_three_mixed_lines=3-rank)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repository', type=Path, required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out', type=Path)
    mode.add_argument('--verify', type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve())
    raw = (json.dumps(result, indent=2)+'\n').encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError('The marked adjoint receipt differs')
    print(result['cartan_minor'], result['ghost_rows'])
