"""Recover Taylor-coordinate Schur multiplicities at fixed trace length and conjugation."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import gzip
import json
from pathlib import Path
from zipfile import ZipFile

from flint import fmpq_mat

from schur_characters import branching, partitions


def dominant(w):
    return tuple(sorted(w[:2],reverse=True) + sorted(w[2:],reverse=True))


def characters(path, maximum):
    result = defaultdict(dict)
    with gzip.open(path, 'rt') as f:
        next(f)
        for line in f:
            n,level,a,b,i,j,k,y,p,stable,finite,identities = map(int,line.split(','))
            w = a,b,i,j,k
            if sum(w) <= maximum:
                if (y,p) in result[w] or stable-finite != identities:
                    raise ValueError('Repeated or inconsistent character row')
                result[w][y,p] = (stable,finite)
    return result


def agreements(where,w,row):
    if w in where and where[w] != row:
        raise ArithmeticError(('Independent input columns disagree', w))
    where[w] = row


def native_values(record):
    result = {}
    for row in record['rows']:
        for s in row['sectors']:
            h = s['cohomology']
            values = (h,h-s['fortuitous_quotient'],len(s['products_basis']))
            if any(values):
                result[row['length'],s['parity']] = values
    return result


def observed(data, n, maximum, extra):
    values = {}
    current, = (r for r in json.loads((data/'one-direction-census.json').read_bytes()) if r['colours'] == n)
    for col in current['charges']:
        a,t = col['dotted'],col['theta']
        if a+t <= maximum:
            agreements(values,(a,0,t,0,0),{(b['length'],b['parity']):
                       (len(b['finite_basis']),len(b['finite_basis']),b['proper_products'])
                       for b in col['blocks'] if b['finite_basis']})
    base = data/f'su{n}-through16.zip'
    for path in (base,extra):
        with ZipFile(path) as z:
            if len(set(z.namelist())) != len(z.namelist()):
                raise ValueError('A native certificate member is duplicated')
            if path == extra:
                scope = json.loads(z.read('scope.json'))
                if scope['colours'] != n or scope['base_sha256'] != sha256(base.read_bytes()).hexdigest():
                    raise ValueError('The native columns belong to a different finite-colour calculation')
            for name in z.namelist():
                if not name.startswith(f'su{n}/'):
                    continue
                w = tuple(map(int,Path(name).stem.split('-')))
                if sum(w) <= maximum:
                    record = json.loads(z.read(name))
                    if tuple(record['weight']) != w:
                        raise ValueError('Invalid native charge member')
                    agreements(values,dominant(w),native_values(record))
    return values


def weight_row(w, coordinates, dims, measured):
    values = []
    for y,p in coordinates:
        values.extend((*dims[w][y,p],*measured[w].get((y,p),(0,0,0))))
    return values


def integral(vector):
    if any(x.q != 1 or x < 0 for x in vector):
        raise ArithmeticError('A covariant multiplicity is fractional or negative')
    return list(map(int,vector))


def calculate(data, n, maximum, extra):
    dims = characters(data/f'su{n}-cochains.csv.gz',maximum)
    measured = observed(data,n,maximum,extra)
    groups = []
    totals = defaultdict(Counter)
    for q in range(maximum+1):
        diagrams = [p for p in partitions(q) if len(p)<3 or p[2]<=3]
        coordinates = [(y,p) for y in range(q+1) for p in (-1,1)]
        order = sorted((w for w in measured if sum(w)==q),
                       key=lambda w:(max(sum(r) for r in dims[w].values()),w))
        selected, rows = [], []
        for w in order:
            row = [branching(w).get(s,0) for s in diagrams]
            if fmpq_mat(rows+[row]).rank() > len(rows):
                selected.append(w)
                rows.append(row)
            if len(rows) == len(diagrams):
                break
        if len(rows) != len(diagrams):
            raise ArithmeticError(('Insufficient independent native weights',q,len(rows),len(diagrams)))
        basis = fmpq_mat(rows)
        solution = basis.solve(fmpq_mat([weight_row(w,coordinates,dims,measured) for w in selected]))
        data_rows = [integral(row) for row in solution.tolist()]
        for v in data_rows:
            for i in range(0,len(v),5):
                s,f,h,m,p = v[i:i+5]
                if not (s>=f>=h>=max(m,p)):
                    raise ArithmeticError('Inconsistent cochain, cohomology, stable or product multiplicities')
        for w in dims:
            if sum(w)!=q:
                continue
            key=dominant(w)
            vals = integral((fmpq_mat([[branching(key).get(s,0) for s in diagrams]])*solution).tolist()[0])
            if key in measured and vals != weight_row(key,coordinates,dims,measured):
                raise ArithmeticError(('Reconstruction differs from an available native charge',w))
            level = 2*q + sum(w[:2]); summary=totals[level]
            previous = {-1:0,1:0}
            for i,(y,p) in enumerate(coordinates):
                stable,finite,h,m,products = vals[5*i:5*i+5]
                if dims[w][y,p] != (stable,finite):
                    raise ArithmeticError(('Independent full cochain characters differ',n,w,y,p))
                outgoing = finite-h-previous[p]
                if outgoing<0 or (y==q and outgoing):
                    raise ArithmeticError('Invalid finite boundary rank')
                previous[p] = outgoing
                summary.update(blocks=1,cohomology=h,stable_image=m,products=products,
                               fortuitous=h-m,positive_mod_products=h-products-int(not q and y==0 and p==1))
        groups.append(dict(degree=q,selected_weights=selected,character_determinant=int(basis.det()),
                           diagrams=diagrams,coordinates=coordinates,multiplicities=data_rows))
    return dict(colours=n, maximum=maximum, columns=['stable_cochains','finite_cochains','cohomology',
                'stable_image','products'], native_sha256=sha256(extra.read_bytes()).hexdigest(),
                degrees=groups, levels=dict(sorted(totals.items())))


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--colours',type=int,choices=(3,4),required=True)
    p.add_argument('--maximum',type=int,required=True)
    p.add_argument('--extra',type=Path,required=True)
    p.add_argument('--data',type=Path,default=Path(__file__).resolve().parent/'data')
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out',type=Path);mode.add_argument('--verify',type=Path)
    a=p.parse_args()
    r=calculate(a.data,a.colours,a.maximum,a.extra)
    encoded=(json.dumps(r,separators=(',',':'))+'\n').encode()
    if a.out:
        a.out.write_bytes(encoded)
    elif a.verify.read_bytes()!=encoded:
        raise ArithmeticError('The Taylor-degree result differs')
