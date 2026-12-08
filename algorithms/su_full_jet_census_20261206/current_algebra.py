"""Resolve one dotted direction and one scalar flavour at every registered length and parity."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path

from frontier import CUTOFFS


def monomials(colours, cutoff):
    """A factor (d,r,e) has trace length d, dotted degree r and e gauginos."""
    result = defaultdict(list)
    factors = [(d, r, e) for d in range(2, colours + 1) for e in (0, 1)
               for r in range(e, (cutoff - 2 * (d - e)) // 3 + 1)]

    def extend(start, dotted, theta, length, chosen):
        result[dotted, theta, length, (-1)**length].append(chosen)
        for index in range(start, len(factors)):
            d, r, odd = factors[index]
            if 3 * (dotted + r) + 2 * (theta + d - odd) <= cutoff:
                extend(index + odd, dotted + r, theta + d - odd, length + d,
                       chosen + (factors[index],))

    extend(0, 0, 0, 0, ())
    return result


def character_columns(path, colours, cutoff):
    columns = defaultdict(dict)
    with gzip.open(path, 'rt') as source:
        for row in csv.DictReader(source):
            a, b, i, j, k = (int(row[key]) for key in ('n_plus', 'n_minus', 'theta_1', 'theta_2', 'theta_3'))
            if (a and b) or sum(bool(m) for m in (i, j, k)) > 1:
                continue
            weight = (a, b, i, j, k)
            length, parity = int(row['Y']), int(row['C'])
            level = 3 * (a + b) + 2 * (i + j + k)
            if (int(row['N']) != colours or int(row['j']) != level or level > cutoff
                    or (length, parity) in columns[weight]):
                raise ValueError('Unexpected or duplicated native charge block')
            columns[weight][length, parity] = int(row['stable']), int(row['finite'])
    return columns


def resolve(data, colours):
    cutoff = CUTOFFS[colours]
    columns = character_columns(data / f'su{colours}-cochains.csv.gz', colours, cutoff)
    finite = monomials(colours, cutoff)
    stable = monomials(cutoff // 2 + 1, cutoff)
    by_charge = defaultdict(list)
    for weight in columns:
        by_charge[sum(weight[:2]), sum(weight[2:])].append(weight)
    totals = defaultdict(Counter)
    certificates = []
    for dotted in range(cutoff // 3 + 1):
        for theta in range((cutoff - 3 * dotted) // 2 + 1):
            ordinary = sorted(by_charge[dotted, theta])
            if len(ordinary) != (2 if dotted else 1) * (3 if theta else 1):
                raise ArithmeticError('The native charge orbit is incomplete')
            counts = columns[ordinary[0]]
            if any(columns[w] != counts for w in ordinary):
                raise ArithmeticError('Cochain characters disagree within the charge orbit')
            level = 3 * dotted + 2 * theta
            incoming = {-1: (0, 0), 1: (0, 0)}
            blocks = []
            for length in range(dotted + theta + 1):
                for parity in (-1, 1):
                    key = dotted, theta, length, parity
                    reps = finite.get(key, ())
                    formal = stable.get(key, ())
                    parents = finite.get((dotted - 1, theta, length, parity), ())
                    translations = sum(bool(x) for x in parents)
                    products = sum(len(x) >= 2 for x in reps)
                    intersection = sum(len(x) >= 2 for x in parents)
                    quotient = len(reps) - int(() in reps) - products - translations + intersection
                    dims = counts[length, parity]
                    ins = incoming[parity]
                    outs = tuple(d - h - b for d, h, b in zip(dims, (len(formal), len(reps)), ins, strict=True))
                    if min(*outs, quotient) < 0 or quotient != sum(
                            len(x) == 1 and x[0][1] == x[0][2] for x in reps):
                        raise ArithmeticError('Inconsistent boundary or indecomposable dimension')
                    blocks.append(dict(length=length, parity=parity, stable_cochains=dims[0],
                                       finite_cochains=dims[1], stable_incoming=ins[0], finite_incoming=ins[1],
                                       stable_outgoing=outs[0], finite_outgoing=outs[1], stable_cohomology=len(formal),
                                       finite_basis=reps, proper_products=products, translations=translations,
                                       intersection=intersection, positive_quotient=quotient))
                    quantities = dict(blocks=1, nonempty=int(dims[1] != 0), cohomology=len(reps),
                                      proper_products=products, translations=translations, intersection=intersection,
                                      positive_quotient=quotient, fortuitous=0, permanent=len(reps))
                    for key, value in quantities.items():
                        totals[level][key] += len(ordinary) * value
                    incoming[parity] = outs
            if any(any(pair) for pair in incoming.values()) or len(blocks) != len(counts):
                raise ArithmeticError('The length complex does not terminate at the recorded boundary')
            certificates.append(dict(dotted=dotted, theta=theta, ordinary_weights=ordinary, blocks=blocks))
    return dict(colours=colours, cutoff=cutoff, by_level=dict(sorted(totals.items())), charges=certificates)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=Path(__file__).resolve().parent / 'data')
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out', type=Path)
    mode.add_argument('--verify', type=Path)
    args = parser.parse_args()
    result = [resolve(args.data, n) for n in CUTOFFS]
    encoded = (json.dumps(result, separators=(',', ':')) + '\n').encode()
    if args.out:
        args.out.write_bytes(encoded)
    elif args.verify.read_bytes() != encoded:
        raise ArithmeticError('The current-algebra census differs')
