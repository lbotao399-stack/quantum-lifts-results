"""Solve selected native weights together with all proper factors and translation predecessors."""
import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from zipfile import ZipFile

from flint import fmpq

from low_levels import native, save, solve_column
from review_low_levels import as_word, check_column


def name(n, w):
    return f'su{n}/' + '-'.join(map(str,w)) + '.json'


def classes(record):
    result = {}
    for row in record['rows']:
        words = list(map(as_word, row['words']))
        for sector in row['sectors']:
            if sector['cohomology']:
                reps = [{} for _ in range(sector['cohomology'])]
                for i,j,c in sector['class_representatives']['entries']:
                    reps[j][words[i]] = fmpq(c)
                result[row['length'], sector['parity']] = reps
    return result


def solve(repository, data, base, n, targets, scratch, out):
    su = native(repository)
    domain = {w for t in targets for w in product(*(range(i+1) for i in t))}
    dims = defaultdict(dict)
    with gzip.open(data/f'su{n}-cochains.csv.gz', 'rt') as f:
        next(f)
        for line in f:
            g,level,a,b,i,j,k,y,p,formal,finite,rel = map(int,line.split(','))
            w = a,b,i,j,k
            if w in domain:
                if g != n or formal-finite != rel or (y,p) in dims[w]:
                    raise ArithmeticError('Invalid finite-colour character input')
                dims[w][y,p] = (formal,finite)
    if set(dims) != domain:
        raise ValueError('A required charge is outside the registered character table')
    base_hash = sha256(base.read_bytes()).hexdigest()
    scratch.mkdir(parents=True, exist_ok=True)
    known = {}
    totals = Counter()
    temporary = out.with_name(out.name + '.writing')
    with ZipFile(base) as old, ZipFile(temporary, 'w') as archive:
        original = set(old.namelist())
        if len(original) != len(old.namelist()):
            raise ValueError('Duplicate lower charge')
        for w in sorted(domain, key=lambda w: (3*sum(w[:2])+2*sum(w[2:]), w)):
            tag = name(n, w)
            if tag in original:
                record = json.loads(old.read(tag))
                if record['weight'] != list(w):
                    raise ValueError('The lower archive has a different charge')
                known[w] = classes(record)
                continue
            column = dims[w]
            counts = {y: [column[y,-1], column[y,1]] for y in range(sum(w)+1)}
            path = scratch / (Path(tag).stem + '.json.gz')
            if path.exists():
                record = json.loads(gzip.decompress(path.read_bytes()))
                if (record['weight'], record['colours'], record['base_sha256']) != (list(w), n, base_hash):
                    raise ValueError('A native checkpoint has different inputs')
            else:
                rows,_ = solve_column(su, n, w, counts, known, 'antisymmetrizer')
                record = dict(weight=list(w), colours=n, base_sha256=base_hash, rows=rows)
            # The second implementation constructs the literal differential, evaluates
            # finite identities on traceless matrices and checks all products and derivatives.
            check_column(su, n, w, column, record, known, totals)
            if not path.exists():
                tmp = path.with_suffix('.writing')
                tmp.write_bytes(gzip.compress(json.dumps(record,separators=(',',':')).encode(), mtime=0))
                tmp.replace(path)
            save(archive, tag, record)
            print(n,w,flush=True)
        save(archive,'scope.json',dict(colours=n,base_sha256=base_hash,targets=sorted(targets),
                                       full_downset_size=len(domain),new_blocks=totals))
    temporary.replace(out)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repository', type=Path, required=True)
    p.add_argument('--base', type=Path, required=True)
    p.add_argument('--data', type=Path, default=Path(__file__).resolve().parent/'data')
    p.add_argument('--colours', type=int, choices=(3,4), required=True)
    p.add_argument('--weight', type=int, nargs=5, action='append', required=True)
    p.add_argument('--scratch', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    ws = {tuple(w) for w in a.weight}
    if any(min(w)<0 for w in ws):
        p.error('All native degrees must be nonnegative')
    solve(a.repository.resolve(), a.data, a.base, a.colours, ws, a.scratch, a.out)
