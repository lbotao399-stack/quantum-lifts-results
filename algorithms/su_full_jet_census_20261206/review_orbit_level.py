"""Replay an orbit archive and its integral Cartan minors on the ordinary charge inventory."""
import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import lcm
from pathlib import Path
from zipfile import ZipFile

from flint import nmod_mat

from frontier import blocks
from low_levels import native
from orbit_level import check_letters, dimensions, lower_classes, required_parents
from review_cartan_dressings import CoordinateCheck, review as review_dressings
from review_low_levels import check_column
from weight_columns import classes


THEOREM_SHA256 = 'b107a66d00c105379771911fab6f8dea82a04398b2898ee5eadecebff4b08ecd'


def reviewed_cartan(n, weight, record, witness):
    if (witness['colours'], tuple(witness['weight'])) != (n, weight):
        raise ValueError('Cartan minor belongs to a different charge')
    representatives = classes(record)
    theta = [i for i, value in enumerate(weight[2:]) if value]
    letters = [(a, b, t) for a in range(weight[0]+1) for b in range(weight[1]+1)
               for k in range(len(theta)+1) for t in combinations(theta, k) if a or b or t]
    check = CoordinateCheck(None, n, weight, letters)
    ranks = {}
    for row in witness['rows']:
        key = row['length'], row['parity']
        vectors = representatives.pop(key)
        size = len(vectors)
        if row['cartan'] != size or row['cohomology'] != size:
            raise ValueError('Expected a full restriction minor')
        monomials = [check.monomial(m, (1+sum(weight)).bit_length(), key[0])
                     for m in row['coordinate_monomials']]
        if len(monomials) != size or len(set(monomials)) != size:
            raise ValueError('Incorrect Cartan coordinate count')
        matrix = nmod_mat(size, size, 1000003)
        for j, vector in enumerate(vectors):
            scale = lcm(*(int(c.q) for c in vector.values()))
            polynomial = check.polynomial((w, int(scale*c)) for w, c in vector.items())
            for i, m in enumerate(monomials):
                matrix[i,j] = polynomial.get(m, 0) % 1000003
        det = int(matrix.det())
        if not det or det != row['determinant']:
            raise ArithmeticError(('Wrong Cartan determinant', weight, key))
        ranks[key] = size
    if representatives:
        raise ValueError('Missing Cartan minor')
    check.evaluate.cache_clear()
    check.trace.cache_clear()
    return ranks


def review(repository, data, archive, base, schur, minors, n, level):
    theorem = repository/'algorithms/perturbative_cartan_targets.md'
    if sha256(theorem.read_bytes()).hexdigest() != THEOREM_SHA256:
        raise ValueError('The pinned pagewise Cartan statement or its hypotheses differ')
    su = native(repository)
    domain = defaultdict(set)
    for _, lev, a, b, i, j, k, y, p in blocks(n, level):
        if lev == level:
            domain[a,b,i,j,k].add((y,p))
    dims = dimensions(data, n, level)
    parents = lower_classes(base, n)
    minor_data = json.loads(gzip.decompress(minors.read_bytes()))
    contributions, sectors, seen, members, diagonals = Counter(), {}, set(), set(), set()
    with ZipFile(archive) as z:
        manifest = json.loads(z.read('level.json'))
        if ((manifest['colours'], manifest['level']) != (n, level)
                or manifest['base_sha256'] != sha256(base.read_bytes()).hexdigest()
                or manifest['schur_sha256'] != sha256(schur.read_bytes()).hexdigest()
                or manifest['letter_checks'] != check_letters(level)):
            raise ValueError('Incorrect level, inputs or letter transport')
        for entry in manifest['representatives']:
            name = entry['member']
            record = json.loads(z.read(name))
            w = tuple(record['weight'])
            orbit = {a+b for a,b in product(set(permutations(w[:2])), set(permutations(w[2:])))}
            if (w != max(orbit) or name != '-'.join(map(str,w))+'.json' or name in members
                    or seen & orbit or entry['orbit'] != [list(t) for t in sorted(orbit)]
                    or record['colours'] != n or record['base_sha256'] != manifest['base_sha256']
                    or any(set(dims[t]) != domain[t] or dims[t] != dims[w] for t in orbit)):
                raise ValueError(('Invalid orbit or cochain dimensions', name))
            members.add(name)
            seen.update(orbit)
            counts = Counter(registered_blocks=len(domain[w]), fortuitous=0, positive_quotient=0)
            if 'nonzero_sectors' in record:
                rows = review_dressings(repository, base, schur, record)
                if rows != record['review']:
                    raise ArithmeticError('The archived dressing review differs')
                ranks = {(s['length'],s['parity']):s['cohomology'] for s in rows}
                for s in rows:
                    h, products, translations = s['cohomology'], s['products'], s['translations']
                    counts.update(cohomology=h, nonzero=1, products=products, translations=translations,
                                  intersection=products+translations-h)
                diagonals.add(name)
            else:
                if record['level'] != level:
                    raise ValueError('Native column belongs to a different level')
                check_column(su, n, w, dims[w], record, required_parents(w, parents), counts)
                ranks = reviewed_cartan(n, w, record, minor_data.pop(name))
            if (counts != Counter(entry['dimensions']) or sum(ranks.values()) != counts['cohomology']
                    or any(p != (-1)**y for y,p in ranks)):
                raise ArithmeticError(('Cohomology, Cartan parity or dressing dimensions differ', w))
            for target in orbit:
                for (y,p), h in ranks.items():
                    sectors[target,y,p] = h
            for key, value in counts.items():
                contributions[key] += len(orbit)*value
        if (seen != set(domain) or members | {'level.json'} != set(z.namelist())
                or len(z.namelist()) != len(members)+1 or sorted(diagonals) != manifest['diagonal_members']
                or minor_data or (manifest['ordinary_charges'], manifest['dominant_charges']) != (len(seen),len(members))
                or contributions != Counter(manifest['dimensions'])):
            raise ValueError('Incomplete archive or invalid aggregate counts')
    chains = Counter(min(w[2:]) for w in seen if not min(w[:2]))
    maximum = max(chains)
    if sum((r+1)*count for r,count in chains.items()) != len(seen):
        raise ValueError('The page-order chains do not exhaust the level')
    by_order = []
    for order in range(1, maximum+1):
        edges = []
        for (w,y,p), source in sorted(sectors.items()):
            target = (*[x+order for x in w[:2]], *[x-order for x in w[2:]])
            dest = sectors.get((target,y+1-order,p), 0)
            if dest:
                edges.append(dict(weight=w, length=y, parity=p, source=source, target=dest))
        by_order.append(dict(order=order, pairs=len(edges), sum_rank_upper_bounds=sum(min(r['source'],r['target'])
                             for r in edges), **({'pairs_at_maximum_order':edges} if order==maximum else {})))
    cartan_rank = sum(sectors.values())
    if cartan_rank != contributions['cohomology']:
        raise ArithmeticError('A possible incoming target remains outside the injectivity proof')
    # The pinned theorem annihilates each page image after Cartan restriction.
    # Full target rank at every charge inductively makes every image zero.
    return dict(colours=n, level=level, archive_sha256=sha256(archive.read_bytes()).hexdigest(),
                cartan_sha256=sha256(minors.read_bytes()).hexdigest(), ordinary_charges=len(seen),
                dominant_charges=len(members), diagonal_dressing_charges=len(diagonals),
                registered_blocks=contributions.pop('registered_blocks'), **contributions,
                cartan_rank=cartan_rank, same_parity_endpoints=by_order, cartan_theorem_sha256=THEOREM_SHA256,
                chains_by_maximum_order=[chains[r] for r in range(maximum+1)],
                induced_rank_sums=[0]*maximum, permanent=cartan_rank)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repository', type=Path, required=True)
    parser.add_argument('--data', type=Path, default=Path(__file__).resolve().parent/'data')
    parser.add_argument('--colours', type=int, choices=(3,4), required=True)
    parser.add_argument('--level', type=int, required=True)
    for key in ('archive','base','schur','minors'):
        parser.add_argument('--'+key, type=Path, required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out', type=Path)
    mode.add_argument('--verify', type=Path)
    a = parser.parse_args()
    report = review(a.repository.resolve(), a.data, a.archive, a.base, a.schur, a.minors, a.colours, a.level)
    if a.out:
        a.out.write_text(json.dumps(report, indent=2)+'\n')
    elif json.loads(a.verify.read_bytes()) != json.loads(json.dumps(report)):
        raise ArithmeticError('The independent archive review differs')
    print(json.dumps(report), flush=True)
