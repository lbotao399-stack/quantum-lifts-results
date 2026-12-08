"""Verify complete classical level certificates using integer colour evaluations and exact ranks."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
import gzip
from itertools import groupby, product
import json
from pathlib import Path
import sys
from zipfile import ZipFile

from flint import fmpq_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "charge_fibre_discovery_20261205"))
from cochains import as_word
from filtered import columns, join, unpacked
from review import classical, independent_frame, multiplicity


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def identity(size):
    result = fmpq_mat(size, size)
    for i in range(size):
        result[i, i] = 1
    return result


def content(word):
    return tuple(sorted(letter for trace in word for letter in trace))


@lru_cache(4096)
def check_colour(n, shape, patterns, basis, coordinates):
    # Relabelling letters of the same parity preserves the polynomial identity.
    letters = [(i + 1, 0, () if odd else (0,)) for i, (count, odd) in enumerate(shape)]
    entries = tuple(letter for letter, (count, _) in zip(letters, shape, strict=True) for _ in range(count))
    words = [tuple(tuple(letters[i] for i in tr) for tr in word) for word in patterns]
    matrix = fmpq_mat(len(basis), len(words))
    for i, j, value in coordinates:
        matrix[i, j] = value
    dim = multiplicity(n, tuple(sorted(shape)))
    require(dim == len(basis), "Wrong finite-colour multiplicity for this letter content")
    return independent_frame(n, entries, words, basis, matrix, 20261206 + n)


def check_relations(n, words, basis, project):
    require(len(set(basis)) == len(basis) and all(0 <= i < len(words) for i in basis),
            "Invalid finite trace basis")
    require(columns(project, basis) == identity(len(basis)), "The finite trace coordinates are not normalized on their basis")
    assigned = 0
    for letters, items in groupby(enumerate(words), key=lambda item: content(item[1])):
        group = list(items)
        start = group[0][0]
        end = group[-1][0] + 1
        counts = Counter(letters)
        labels = {v: i for i, v in enumerate(sorted(counts))}
        shape = tuple((counts[l], len(l[2]) % 2 == 0) for l in labels)
        rows = [i for i, col in enumerate(basis) if start <= col < end]
        require(rows == list(range(assigned, assigned + len(rows))), "Nonconsecutive colour sectors")
        assigned += len(rows)
        coords = tuple((i, j, str(project[k, start+j])) for i, k in enumerate(rows)
                       for j in range(end-start) if project[k, start+j])
        patterns = tuple(tuple(tuple(labels[l] for l in tr) for tr in word) for _, word in group)
        check_colour(n, shape, patterns, tuple(basis[i]-start for i in rows), coords)
    require(assigned == len(basis), "Unaccounted finite trace basis elements")


def split_words(su, words, parity):
    lookup = {w: i for i, w in enumerate(words)}
    orbits = []
    for i, w in enumerate(words):
        sign, partner = su.conjugate_word(w)
        j = lookup[partner]
        if i < j or (i == j and sign == parity):
            orbits.append((i, j, parity * sign))
    result = fmpq_mat(len(words), len(orbits))
    for k, (i, j, phase) in enumerate(orbits):
        result[i, k] = 1
        if j != i:
            result[j, k] = phase
    return result


def action(words, target):
    matrix = fmpq_mat(len(target), len(words))
    for j, w in enumerate(words):
        for v, c in classical(w).items():
            matrix[target[v], j] = c
    return matrix


def expressions(words, matrix):
    return [{w: matrix[i, j] for i, w in enumerate(words) if matrix[i, j]}
            for j in range(matrix.ncols())]


def dressings(su, weight, length, parity, classes, where, projector, sector):
    h = sector['cohomology']
    expected = {kind: {} for kind in ('products', 'translations')}
    for kind in expected:
        for key, values in sector[kind]:
            key = tuple(tuple(v) if isinstance(v, list) else v for v in key)
            require(key not in expected[kind], 'Repeated dressing witness')
            expected[kind][key] = values
    vectors = {kind: [] for kind in expected}

    def check(kind, key, terms):
        terms = su.canonical(terms)
        terms = [(where[w], c) for w, c in terms.items()]
        vals = [str(sum((projector[i, j] * c for j, c in terms), 0)) for i in range(h)]
        if any(v != '0' for v in vals):
            require(expected[kind].pop(key, None) == vals, 'Incorrect or omitted dressing')
            vectors[kind].append(vals)

    if h:
        for left in product(*(range(x+1) for x in weight)):
            right = tuple(x-y for x, y in zip(weight, left, strict=True))
            if left > right or not any(left) or not any(right):
                continue
            for (y, p), basis in classes[left].items():
                k, q = length-y, parity*p
                for i, v in enumerate(basis):
                    for j, u in enumerate(classes[right].get((k, q), ())):
                        if left == right and (y, p, i) > (k, q, j):
                            continue
                        terms = Counter()
                        for a, c in v.items():
                            for b, d in u.items():
                                terms[a+b] += c*d
                        check('products', (left,y,p,i,right,k,q,j), terms)
        for direction in range(2):
            if not weight[direction]:
                continue
            parent = list(weight)
            parent[direction] -= 1
            for i, v in enumerate(classes[tuple(parent)].get((length, parity), ())):
                terms = Counter()
                for w, c in v.items():
                    for k, tr in enumerate(w):
                        for j, letter in enumerate(tr):
                            raised = list(letter)
                            raised[direction] += 1
                            moved = tr[:j] + (tuple(raised),) + tr[j+1:]
                            terms[w[:k] + (moved,) + w[k+1:]] += raised[direction]*c
                check('translations', (direction, i), terms)
    require(not any(expected.values()), 'Unexpected dressing in archive')
    ranks = []
    for kind, rows in vectors.items():
        indices = sector[kind+'_basis']
        # The archived basis selects columns in the archived order, regardless of review order.
        given = [row for _, row in sector[kind]]
        require(len(set(indices)) == len(indices) and all(0 <= i < len(given) for i in indices),
                'Invalid dressing basis indices')
        rank = fmpq_mat(rows).rank() if rows else 0
        chosen = fmpq_mat([given[i] for i in indices]).rank() if indices else 0
        require(chosen == len(indices) == rank, 'Incomplete dressing basis')
        ranks.append(rank)
    all_rows = vectors['products'] + vectors['translations']
    joint = fmpq_mat(all_rows).rank() if all_rows else 0
    intersection = sum(ranks)-joint
    primitive = h-joint-int(not any(weight) and length == 0 and parity == 1)
    require((sector['intersection'], sector['positive_quotient']) == (intersection, primitive),
            'Incorrect product/translation quotient')
    return dict(products=ranks[0], translations=ranks[1], intersection=intersection, positive_quotient=primitive)


def check_column(su, n, weight, counts, record, classes, total):
    spaces = {}
    records = {r['length']: r for r in record['rows']}
    require(len(records) == len(record['rows']), 'Duplicate cochain length')
    for length in range(-1, sum(weight)+2):
        r = records.get(length, {})
        words = list(map(as_word, r.get('words', [])))
        basis = r.get('finite_basis', [])
        pi = unpacked(r['finite_quotient']) if r else fmpq_mat(0,0)
        where = {w: i for i, w in enumerate(words)}
        require(pi.nrows() == len(basis) and pi.ncols() == len(where) == len(words), 'Incorrect trace dimensions')
        for w in words:
            letters = content(w)
            charge = (sum(l[0] for l in letters), sum(l[1] for l in letters),
                      *(sum(i in l[2] for l in letters) for i in range(3)))
            require(charge == weight and len(letters) == length and su.canonical_multi(w) == (1,w) and
                    all(len(tr) >= 2 for tr in w), 'Invalid stable native trace')
            require(all(l[0] >= 0 and l[1] >= 0 and tuple(sorted(set(l[2]))) == l[2] and
                        set(l[2]) <= {0,1,2} and (l[0] or l[1] or l[2]) for l in letters), 'Invalid native letter')
        check_relations(n, words, basis, pi)
        split = {p: split_words(su, words, p) for p in (-1,1)}
        for p, m in split.items():
            require((m.ncols(), (pi*m).rank()) == counts.get((length,p), (0,0)), 'Character/parity dimension mismatch')
        # A finite relation cannot mix different letter contents.
        if r:
            contents = [content(w) for w in words]
            require(all(contents[basis[i]] == contents[j] for i,j,_ in r['finite_quotient']['entries']),
                    'Finite coordinates mix distinct letter contents')
        spaces[length] = words, where, basis, pi, split
    require(set(records) == {y for y, s in spaces.items() if s[0]}, 'Missing or extraneous trace space')
    maps = {}
    for y in range(-1, sum(weight)+1):
        words, _, basis, pi, _ = spaces[y]
        target = spaces[y+1]
        d = action(words, target[1])
        if y in records:
            require(d == unpacked(records[y]['classical_differential']), 'Native letter differential differs')
        reduced = target[3]*d
        require(columns(reduced, basis)*pi == reduced, 'The differential fails to descend')
        maps[y] = d
    classes[weight] = {}
    for y, r in records.items():
        words, where, _, pi, split = spaces[y]
        d, incoming = maps[y], maps[y-1]
        require(not d*incoming, 'Nonzero squared differential')
        require(sorted(s['parity'] for s in r['sectors']) == [-1,1], 'Missing or duplicate conjugation sector')
        for s in r['sectors']:
            p = s['parity']
            formal = d*split[p]
            finite = spaces[y+1][3]*formal
            before = pi*incoming*spaces[y-1][4][p]
            out_rank, in_rank = finite.rank(), before.rank()
            h = counts[y,p][1] - out_rank - in_rank
            require((out_rank,in_rank,h) == (s['outgoing_rank'],s['incoming_rank'],s['cohomology']), 'Cohomology rank mismatch')
            reps = unpacked(s['class_representatives'])
            left = unpacked(s['nonexactness_covectors'])*pi
            require((reps.nrows(),reps.ncols(),left.nrows()) == (len(words),h,h) and
                    left*reps == identity(h) and not left*incoming and
                    not spaces[y+1][3]*d*reps and not left*split[-p],
                    'Cycle, nonexactness or parity pairing failed')
            # Check the parity of each displayed representative before finite reduction.
            for i, w in enumerate(words):
                sign, other = su.conjugate_word(w)
                j = where[other]
                require(all(reps[j,k] == p*sign*reps[i,k] for k in range(h)), 'Wrong cycle parity')
            if h:
                restricted = left*split[p]
                stacked = join(formal.transpose(), restricted.transpose()).transpose()
                stable_image = stacked.rank()-formal.rank()
                classes[weight][y,p] = expressions(words, reps)
            else:
                stable_image = 0
            require(h-stable_image == s['fortuitous_quotient'], 'Incorrect stable-cycle image')
            total.update(dressings(su,weight,y,p,classes,where,left,s))
            total.update(cohomology=h, nonzero=int(h>0), fortuitous=h-stable_image)


def verify(repository, directory, path, n, through):
    sys.path.insert(0, str(repository/'algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync'))
    import su_trace_adapter_v1 as su
    domain = defaultdict(dict)
    with gzip.open(directory/f'su{n}-cochains.csv.gz', 'rt') as f:
        next(f)
        for line in f:
            group, level, a, b, u, v, w, length, parity, stable, finite, _ = map(int,line.split(','))
            if level <= through:
                require(group == n, 'Wrong group in character table')
                domain[level,(a,b,u,v,w)][length,parity] = stable, finite
    classes, levels = {}, defaultdict(Counter)
    with ZipFile(path) as z:
        names = {'levels.json'}
        for (level, weight), dims in sorted(domain.items()):
            name = f'su{n}/'+'-'.join(map(str,weight))+'.json'
            r = json.loads(z.read(name))
            require((r['level'],tuple(r['weight'])) == (level,weight), 'Wrong charge column')
            names.add(name)
            levels[level]['registered_blocks'] += len(dims)
            check_column(su,n,weight,dims,r,classes,levels[level])
        require(sorted(names) == sorted(z.namelist()), 'Archive differs from the registered domain')
        rows = [dict(colours=n, level=l, **t) for l,t in sorted(levels.items())]
        archived = json.loads(z.read('levels.json'))
        for a,b in zip(rows,archived,strict=True):
            require(Counter(a) == Counter(b), 'Level totals differ')
    return dict(colours=n, through=through, charges=len(domain), sha256=sha256(path.read_bytes()).hexdigest(), levels=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repository', type=Path, required=True)
    parser.add_argument('--data', type=Path, default=Path(__file__).resolve().parent/'data')
    parser.add_argument('--archive', type=Path, required=True)
    parser.add_argument('--colours', type=int, choices=(3,4), required=True)
    parser.add_argument('--through', type=int, required=True)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    result = verify(args.repository.resolve(),args.data,args.archive,args.colours,args.through)
    if args.out:
        args.out.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(dict(colours=result['colours'], through=result['through'], charges=result['charges'],
                          cohomology=sum(r.get('cohomology',0) for r in result['levels']))))
