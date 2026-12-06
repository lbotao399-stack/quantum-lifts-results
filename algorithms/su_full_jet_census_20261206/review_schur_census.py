"""Replay the covariant character calculation by signed permutation cycles and native charge blocks."""
import argparse
from collections import Counter
from functools import cache
from hashlib import sha256
from math import factorial, prod
from pathlib import Path
import json
import sys
from zipfile import ZipFile

from flint import fmpz_mat
from schur_census import characters


@cache
def cycle_coefficients(cycles):
    if not cycles:
        return {(0,0,0,0,0):1}
    r, *tail = cycles
    ans = Counter()
    for prev, value in cycle_coefficients(tuple(tail)).items():
        for i in range(5):
            new = list(prev)
            new[i] += r
            ans[tuple(new)] += value if i<2 else (-1)**(r-1)*value
    return ans


def coefficients(degree, repository):
    source = repository/'algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/src'
    sys.path.insert(0,str(source))
    from exact_dims import character,partitions
    cycles = partitions(degree)
    shapes = [s for s in cycles if len(s)<3 or s[2]<=3]
    scale = factorial(degree)
    unit = {rho:scale//prod(r**m*factorial(m) for r,m in Counter(rho).items()) for rho in cycles}
    power = {rho:cycle_coefficients(rho) for rho in cycles}
    weights = set().union(*(r.keys() for r in power.values()))
    out = {}
    for w in weights:
        vals = []
        for shape in shapes:
            val,rem = divmod(sum(character(shape,rho)*unit[rho]*power[rho].get(w,0) for rho in cycles),scale)
            if val<0 or rem:
                raise ArithmeticError('Nonintegral Taylor multiplicity from signed cycle traces')
            vals.append(val)
        out[w] = vals
    return shapes,out


def compare(record,n,expected,tally):
    w=tuple(record['weight'])
    for row in record['rows']:
        y=row['length']
        for sector in row['sectors']:
            p=sector['parity']
            h,m,products=expected[w][y,p][2:]
            if (sector['cohomology'],sector['fortuitous_quotient'],len(sector['products_basis'])) != (h,h-m,products):
                raise ArithmeticError(('Native cohomology or subspace differs',n,w,y,p))
    # Include cochain-zero lengths and both parities in the scope of this comparison.
    observed={(row['length'],s['parity']):s['cohomology'] for row in record['rows'] for s in row['sectors']}
    if any(observed.get(k,0)!=value[2] for k,value in expected[w].items()):
        raise ArithmeticError('Missing native cohomology length or parity')
    tally.update(charges=1,blocks=len(expected[w]),cohomology=sum(observed.values()))


def review(repository,data,certificate,controls):
    result=json.loads(certificate.read_bytes())
    n,maximum=result['colours'],result['maximum']
    dims=characters(data/f'su{n}-cochains.csv.gz',maximum)
    expected={}
    checked=Counter()
    if [layer['degree'] for layer in result['degrees']] != list(range(maximum+1)):
        raise ValueError('Incomplete degree inventory')
    levels = {}
    for layer in result['degrees']:
        q=layer['degree']
        diagrams,values=coefficients(q,repository)
        if diagrams!=list(map(tuple,layer['diagrams'])):
            raise ArithmeticError('Incomplete Taylor diagram inventory')
        selected=list(map(tuple,layer['selected_weights']))
        matrix=fmpz_mat([values[w] for w in selected])
        if not matrix.det() or matrix.det()!=layer['character_determinant']:
            raise ArithmeticError('The independent character determinant differs')
        multiplicities=fmpz_mat(layer['multiplicities'])
        pairs = [(y,p) for y in range(q+1) for p in (-1,1)]
        if (list(map(tuple,layer['coordinates'])) != pairs or
                (multiplicities.nrows(),multiplicities.ncols()) != (len(diagrams),5*len(pairs))):
            raise ArithmeticError('Incorrect multiplicity table shape')
        weight_list=sorted(values)
        all_entries=(fmpz_mat([values[w] for w in weight_list])*multiplicities).tolist()
        for w,entries in zip(weight_list,all_entries,strict=True):
            items={}
            level = 2*q+w[0]+w[1]
            counts = levels.setdefault(str(level),Counter())
            for i,(y,p) in enumerate(layer['coordinates']):
                x=tuple(map(int,entries[5*i:5*i+5]))
                if len(x)!=5 or dims[w][y,p]!=x[:2]:
                    raise ArithmeticError('Character-derived finite or stable cochains disagree')
                stable,finite,h,stable_image,products=x
                if not (0 <= stable_image <= h <= finite <= stable and 0 <= products <= h):
                    raise ArithmeticError('Dimension bound failed at an ordinary weight')
                counts.update(blocks=1,cohomology=h,stable_image=stable_image,products=products,
                              fortuitous=h-stable_image,positive_mod_products=h-products-int(q==0 and y==0 and p==1))
                items[y,p]=x
            if w in expected or set(items)!=set(dims[w]):
                raise ArithmeticError('Duplicated weight or incomplete coordinate list')
            expected[w]=items
        checked.update(diagrams=len(diagrams),ordinary_weights=len(values))
    if set(expected)!=set(dims):
        raise ArithmeticError('Not every native Taylor charge was reconstructed')
    if {k:dict(v) for k,v in levels.items()} != result['levels']:
        raise ArithmeticError('The reported physical-level totals differ from the signed-cycle calculation')
    receipts=[]
    for path in controls:
        tally=Counter()
        with ZipFile(path) as archive:
            for name in archive.namelist():
                if not name.startswith(f'su{n}/'):
                    continue
                w=tuple(map(int,Path(name).stem.split('-')))
                if w in expected:
                    record=json.loads(archive.read(name))
                    if tuple(record['weight'])!=w:
                        raise ArithmeticError('Incorrect control charge')
                    compare(record,n,expected,tally)
        if not tally:
            raise ValueError('The supplied control archive has no applicable charges')
        receipts.append(dict(sha256=sha256(path.read_bytes()).hexdigest(),**tally))
    return dict(colours=n,degree_through=maximum,certificate_sha256=sha256(certificate.read_bytes()).hexdigest(),
                character_checks=dict(checked,blocks=sum(map(len,expected.values()))),native_controls=receipts)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repository',type=Path,required=True)
    p.add_argument('--data',type=Path,default=Path(__file__).resolve().parent/'data')
    p.add_argument('--certificate',type=Path,required=True)
    p.add_argument('--control',type=Path,action='append',required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out',type=Path);mode.add_argument('--verify',type=Path)
    a=p.parse_args()
    encoded=(json.dumps(review(a.repository,a.data,a.certificate,a.control),indent=2)+'\n').encode()
    if a.out:
        a.out.write_bytes(encoded)
    elif a.verify.read_bytes()!=encoded:
        raise ArithmeticError('Independent character review differs')
