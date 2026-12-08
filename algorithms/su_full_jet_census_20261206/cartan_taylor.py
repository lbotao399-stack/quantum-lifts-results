"""Test Cartan injectivity on every Taylor diagram through total degree eight."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from cartan_minors import minors
from frontier import blocks
from low_levels import native
from review_orbit_level import THEOREM_SHA256, reviewed_cartan
from review_schur_census import coefficients
from schur_characters import branching, partitions
from weight_columns import name


# Native weights that supply the diagrams absent from level 18 and the two-coordinate faces.
SUPPLEMENT = ((0,0,2,2,0), (0,0,3,2,0), (3,2,0,0,0), (0,0,4,2,0),
              (0,0,3,3,0), (0,0,3,2,1), (6,2,0,0,0))


def input_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def tested_axes(census, review):
    if review['cartan_prime'] != 1000003 or review['cutoff'] != census['cutoff']:
        raise ValueError('Incorrect current-algebra input')
    pivots = {}
    for a,t,y,h,_,det in review['cartan_minors']:
        if not 0 < det < review['cartan_prime'] or (a,t,y) in pivots:
            raise ValueError('Invalid current-algebra minor')
        pivots[a,t,y] = h
    weights = set()
    for item in census['charges']:
        a,t = item['dotted'], item['theta']
        for sector in item['blocks']:
            h, y = len(sector['finite_basis']), sector['length']
            if h and (sector['parity'] != (-1)**y or pivots.pop((a,t,y)) != h):
                raise ArithmeticError('The one-direction minors do not span the classical space')
        weights.add((a,0,t,0,0))
    if pivots:
        raise ValueError('Unassigned current-algebra minor')
    return weights


def uncovered_targets(n, cutoff, tested_degree):
    by_level = defaultdict(Counter)
    for _, j, a, b, i, k, l, y, p in blocks(n, cutoff):
        if y or p != 1:
            continue
        for r in range(1, min(i,k,l)+1):
            target = a+r, b+r, i-r, k-r, l-r
            if 3*sum(target[:2])+2*sum(target[2:]) != j:
                raise ArithmeticError('Target leaves the physical level')
            by_level[j][r] += int(sum(target)>tested_degree)
    return {j:dict(sorted(row.items())) for j,row in sorted(by_level.items())}


def run(repository, data, n):
    native(repository)
    if input_hash(repository/'algorithms/perturbative_cartan_targets.md') != THEOREM_SHA256:
        raise ValueError('The pagewise Cartan statement or hypotheses differ')
    census = data/'one-direction-census.json'
    axes_review = data/'one-direction-review.json'
    level, level_review = (data/f'su{n}-level18{ext}' for ext in ('.zip','-review.json'))
    lower, extra = (data/f'su{n}-{tag}.zip' for tag in ('through16','schur8-native'))
    char, char_review = (data/f'su{n}-schur8{s}.json' for s in ('','-review'))
    pins = {p.name:input_hash(p) for p in (census,axes_review,level,level_review,lower,extra,char,char_review)}
    axes, = (r for r in json.loads(census.read_bytes()) if r['colours'] == n)
    checked, = (r for r in json.loads(axes_review.read_bytes()) if r['colours'] == n)
    support = tested_axes(axes, checked)
    receipt = json.loads(level_review.read_bytes())
    if (receipt['archive_sha256'] != pins[level.name] or receipt['cartan_rank'] != receipt['cohomology']
            or receipt['cartan_theorem_sha256'] != THEOREM_SHA256 or receipt['colours'] != n):
        raise ValueError('The complete level does not have verified Cartan rank')
    with ZipFile(level) as z:
        manifest = json.loads(z.read('level.json'))
        support.update(tuple(w) for item in manifest['representatives'] for w in item['orbit'])
    witnesses = []
    with ZipFile(lower) as ordinary, ZipFile(extra) as additional:
        for w in SUPPLEMENT:
            archive = additional if w == (6,2,0,0,0) else ordinary
            record = json.loads(archive.read(name(n,w)))
            if tuple(record['weight']) != w:
                raise ValueError('Incorrect supplemental native charge')
            witness = minors(n, record)
            reviewed_cartan(n, w, record, witness)
            witnesses.append(witness)
            support.add(w)
    table = json.loads(char.read_bytes())
    if (table['maximum'] != 8 or table['colours'] != n or table['native_sha256'] != pins[extra.name]
            or json.loads(char_review.read_bytes())['certificate_sha256'] != pins[char.name]):
        raise ValueError('Wrong classical cohomology character')
    layers, totals = [], defaultdict(Counter)
    for degree, layer in enumerate(table['degrees']):
        diagrams, characters = coefficients(degree, repository)
        if (layer['degree'] != degree or list(map(tuple,layer['diagrams'])) != diagrams
                or diagrams != [s for s in partitions(degree) if len(s)<3 or s[2]<=3]):
            raise ValueError('The independent diagram inventories differ')
        candidates = sorted(w for w in support if sum(w)==degree)
        detected = []
        for i,shape in enumerate(diagrams):
            for w in candidates:
                mult = branching(w).get(shape, 0)
                if mult != characters[w][i]:
                    raise ArithmeticError('Strip and signed-cycle projection counts differ')
                if mult:
                    detected.append(dict(diagram=shape, weight=w, projection_multiplicity=mult))
                    break
            else:
                raise ArithmeticError(('An undetected Cartan-kernel diagram remains', n, shape))
        layers.append(detected)
        # Each column is the cohomology multiplicity at a length and conjugation.
        h = [sum(row[2::5]) for row in layer['multiplicities']]
        for w, mult in characters.items():
            per_level = totals[2*degree+sum(w[:2])]
            per_level['blocks'] += len(layer['coordinates'])
            per_level['permanent'] += sum(v*t for v,t in zip(h,mult,strict=True))
    if len(layers)!=9:
        raise ValueError('Incomplete Taylor degree interval')
    if any(t['permanent'] != table['levels'][str(j)]['cohomology']
           or t['blocks'] != table['levels'][str(j)]['blocks'] for j,t in totals.items()):
        raise ArithmeticError('Ordinary charge sums differ from the verified character')
    return dict(colours=n, taylor_degree_through=8, input_sha256=pins, theorem_sha256=THEOREM_SHA256,
                supplemental_minors=witnesses, diagrams=layers, levels=dict(sorted(totals.items())),
                charge_arrows_outside_degree_bound=uncovered_targets(n, axes['cutoff'], 8),
                blocks=sum(t['blocks'] for t in totals.values()), permanent=sum(t['permanent'] for t in totals.values()))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repository', type=Path, required=True)
    parser.add_argument('--data', type=Path, default=Path(__file__).resolve().parent/'data')
    parser.add_argument('--colours', type=int, choices=(3,4), required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out', type=Path)
    mode.add_argument('--verify', type=Path)
    a = parser.parse_args()
    result = run(a.repository.resolve(), a.data, a.colours)
    encoded = (json.dumps(result, separators=(',',':'))+'\n').encode()
    if a.out:
        a.out.write_bytes(encoded)
    elif a.verify.read_bytes() != encoded:
        raise ArithmeticError('The Taylor restriction certificate differs')
    print(result['colours'], result['blocks'], result['permanent'], flush=True)
