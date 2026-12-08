"""Check the current-algebra trace representatives, Cartan minors and archived native quotients."""
import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from math import prod
from pathlib import Path
import json
from random import Random
from zipfile import ZipFile

from flint import fmpq_mat, nmod_mat

from low_levels import derivative, multiply, native
from review_low_levels import as_word, unpacked


PRIME = 1000003


def compositions(total, slots):
    if slots == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for tail in compositions(total - first, slots - 1):
            yield (first, *tail)


def trace_generator(su, degree, dotted, odd, direction, flavour):
    terms = Counter()
    for indices in compositions(dotted, degree):
        if odd and indices[0] == 0:
            continue
        trace = tuple((r if direction == 0 else 0, r if direction == 1 else 0,
                       () if odd and j == 0 else (flavour,)) for j, r in enumerate(indices))
        terms[(trace,)] += indices[0] if odd else 1
    return su.canonical(terms)


def truncated_product(a, b):
    return [sum(a[j] * b[i-j] for j in range(i + 1)) % PRIME for i in range(len(a))]


def diagonal_values(colours, dotted, max_degree, ghosts, rng):
    def diagonal():
        values = [[rng.randrange(PRIME) for _ in range(dotted + 1)] for _ in range(colours - 1)]
        return values + [[-sum(col) % PRIME for col in zip(*values, strict=True)]]

    phi = diagonal()
    ghost = [diagonal() for _ in range(ghosts)]
    even, odd = {}, {}
    for colour, scalar in enumerate(phi):
        power = scalar
        for degree in range(2, max_degree + 1):
            for r in range(1, dotted + 1):
                values = odd.setdefault((degree, r), [0] * ghosts)
                for j, direction in enumerate(ghost):
                    values[j] += sum(i * direction[colour][i] * power[r-i] for i in range(1, r+1))
            power = truncated_product(power, scalar)
            for r, c in enumerate(power):
                even[degree, r] = even.get((degree, r), 0) + c
    return even, odd


def cartan_minor(colours, dotted, theta, length, basis):
    # Each odd factor is evaluated on independent exterior generators. Their top
    # coefficient is the determinant in the order of the factors in the recipe.
    ghosts = length - theta
    seed = 20261206 + 1000000 * colours + 10000 * dotted + 100 * theta + length
    rng = Random(seed)
    rows = []
    for _ in basis:
        even, odd = diagonal_values(colours, dotted, colours, ghosts, rng)
        row = []
        for recipe in basis:
            senses = [odd[d, r] for d, r, e in recipe if e]
            if len(senses) != ghosts:
                raise ArithmeticError('Wrong number of exterior factors in a Cartan representative')
            alternating = int(nmod_mat(senses, PRIME).det()) if ghosts else 1
            row.append(alternating * prod(even[d,r] for d, r, e in recipe if not e) % PRIME)
        rows.append(row)
    determinant = int(nmod_mat(rows, PRIME).det())
    if not determinant:
        raise ArithmeticError(('Singular Cartan coefficient minor', colours, dotted, theta, length))
    return [dotted, theta, length, len(rows), seed, determinant]


def hilbert(colours, cutoff):
    # Multiply the Hilbert factors as series, independently of basis enumeration.
    coefficients = Counter({(0, 0, 0): 1})
    for r in range(cutoff // 3 + 1):
        for d in range(2, colours + 1):
            for e in (0, 1):
                if r < e:
                    continue
                for (a, t, y), c in list(coefficients.items()):
                    k = 1
                    while 3*(a + k*r) + 2*(t + k*(d-e)) <= cutoff:
                        coefficients[a+k*r, t+k*(d-e), y+k*d] += c
                        if e:
                            break
                        k += 1
    return coefficients


def verify(repository, data, census):
    su = native(repository)

    @lru_cache(None)
    def generator(d, r, e, direction, flavour):
        expression = trace_generator(su, d, r, e, direction, flavour)
        if not expression or su.differential(expression) or su.conjugate(expression) != {
                w: (-1)**d * c for w, c in expression.items()}:
            raise ArithmeticError('Incorrect closure or conjugation of a trace generator')
        if r > e:
            previous = generator(d, r-1, e, direction, flavour)
            if derivative(su, previous, direction) != {w: (r-e)*c for w, c in expression.items()}:
                raise ArithmeticError('Incorrect divided-power translation coefficient')
        return expression

    reports = []
    for group in census:
        n, cutoff = group['colours'], group['cutoff']
        for d in range(2, n+1):
            for e in (0, 1):
                for r in range(e, (cutoff - 2*(d-e))//3 + 1):
                    for direction in (0, 1):
                        for flavour in range(3):
                            generator(d, r, e, direction, flavour)
        finite = hilbert(n, cutoff)
        stable = hilbert(cutoff//2 + 1, cutoff)
        checked, minors = Counter(), []
        old = data / f'su{n}-through16.zip'
        with ZipFile(old) as archive:
            for col in group['charges']:
                a, t = col['dotted'], col['theta']
                for block in col['blocks']:
                    y, p = block['length'], block['parity']
                    basis = block['finite_basis']
                    expected = finite[a,t,y] if p == (-1)**y else 0
                    expected_stable = stable[a,t,y] if p == (-1)**y else 0
                    if (len(basis), block['stable_cohomology']) != (expected, expected_stable):
                        raise ArithmeticError('Hilbert coefficient disagrees with the listed trace classes')
                    if basis:
                        minors.append(cartan_minor(n, a, t, y, basis))
                if 3*a + 2*t > 16:
                    continue
                for weight in col['ordinary_weights']:
                    member = f'su{n}/' + '-'.join(map(str, weight)) + '.json'
                    source = json.loads(archive.read(member))
                    lengths = {row['length']: row for row in source['rows']}
                    if source['weight'] != weight:
                        raise ArithmeticError('The native archive has a different weight')
                    for block in col['blocks']:
                        y, p = block['length'], block['parity']
                        basis = block['finite_basis']
                        row = lengths.get(y)
                        checked['registered_blocks'] += 1
                        if row is None:
                            if block['stable_cochains'] or block['finite_cochains'] or basis:
                                raise ArithmeticError('Native and analytic cochain dimensions differ')
                            continue
                        sector, = (s for s in row['sectors'] if s['parity'] == p)
                        old_dims = (sector['cohomology'], sector['incoming_rank'], sector['outgoing_rank'],
                                    len(sector['products_basis']), len(sector['translations_basis']),
                                    sector['intersection'], sector['positive_quotient'], sector['fortuitous_quotient'])
                        new_dims = (len(basis), block['finite_incoming'], block['finite_outgoing'],
                                    block['proper_products'], block['translations'], block['intersection'],
                                    block['positive_quotient'], 0)
                        if old_dims != new_dims:
                            raise ArithmeticError(('Native subquotient disagrees', weight, y, p, old_dims, new_dims))
                        if not basis:
                            continue
                        direction = int(weight[1] > 0)
                        flavour = next((j for j,m in enumerate(weight[2:]) if m), 0)
                        index = {as_word(v): j for j,v in enumerate(row['words'])}
                        representatives = fmpq_mat(len(index), len(basis))
                        for j, factors in enumerate(basis):
                            expr = {(): 1}
                            for d, r, e in factors:
                                expr = multiply(su, expr, generator(d, r, e, direction, flavour))
                            for w, c in expr.items():
                                representatives[index[w],j] = c
                        pairs = unpacked(sector['nonexactness_covectors']) * unpacked(row['finite_quotient'])
                        if not (pairs * representatives).det():
                            raise ArithmeticError('The analytic classes do not pair with the full native quotient')
                        checked['paired_native_classes'] += len(basis)
        checked['generator_instances'] = generator.cache_info().currsize
        reports.append(dict(colours=n, cutoff=cutoff, classical_through16_sha256=sha256(old.read_bytes()).hexdigest(),
                            native_checks=checked, cartan_prime=PRIME, cartan_minors=minors))
        generator.cache_clear()
    return reports


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repository', type=Path, required=True)
    parser.add_argument('--data', type=Path, default=Path(__file__).resolve().parent / 'data')
    parser.add_argument('--census', type=Path, required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out', type=Path)
    mode.add_argument('--verify', type=Path)
    args = parser.parse_args()
    result = verify(args.repository.resolve(), args.data, json.loads(args.census.read_bytes()))
    encoded = (json.dumps(result, separators=(',', ':')) + '\n').encode()
    if args.out:
        args.out.write_bytes(encoded)
    elif args.verify.read_bytes() != encoded:
        raise ArithmeticError('Independent current-algebra review differs')
