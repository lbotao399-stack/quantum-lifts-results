"""Compare signed trace transport with independently solved ordinary charge columns."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from flint import fmpq_mat

from orbit_level import PERMUTATIONS, as_word, dominant, native, rename_weight, rename_word
from filtered import columns, join, unpacked


def basis_matrix(sector, kind):
    h = sector['cohomology']
    rows = [sector[kind][i][1] for i in sector[kind+'_basis']]
    return fmpq_mat(rows).transpose() if rows else fmpq_mat(h,0)


def compare(su, origin, target, permutation, totals):
    direct = {r['length']:r for r in target['rows']}
    if sorted(direct)!=sorted(r['length'] for r in origin['rows']):
        raise ValueError('The two ordinary columns have different nonempty lengths')
    transports = {}
    for r in origin['rows']:
        y = r['length']; s = direct[y]
        lookup = {as_word(w):i for i,w in enumerate(s['words'])}
        order = [rename_word(su,as_word(w),*permutation) for w in r['words']]
        indices = [(phase,lookup[w]) for phase,w in order]
        if sorted(i for _,i in indices)!=list(range(len(lookup))):
            raise ArithmeticError('The signed stable trace map is not bijective')
        transports[y] = indices
    for r in origin['rows']:
        y = r['length']; s = direct[y]; source = transports[y]; target_indices = transports.get(y+1,[])
        old_d = r['classical_differential']['entries']
        transformed = {(target_indices[i][1],source[j][1]):target_indices[i][0]*source[j][0]*int(c) for i,j,c in old_d}
        if transformed!={(i,j):int(c) for i,j,c in s['classical_differential']['entries']}:
            raise ArithmeticError('The transported classical action differs from the direct letter calculation')
        after = unpacked(s['finite_quotient']); before = unpacked(r['finite_quotient'])
        # Actual polynomial coordinates of each signed, transported stable trace.
        projection = fmpq_mat(after.nrows(),len(source))
        for j,(phase,i) in enumerate(source):
            for a in range(after.nrows()):
                if after[a,i]:
                    projection[a,j] = phase*after[a,i]
        finite = columns(projection,r['finite_basis'])
        if finite*before!=projection or finite.rank()!=before.nrows() or finite.nrows()!=before.nrows():
            raise ArithmeticError('Finite identities or the dimension at the transported charge differ')
        for old,new in zip(r['sectors'],s['sectors'],strict=True):
            h = old['cohomology']
            if (old['parity'],h)!=(new['parity'],new['cohomology']):
                raise ArithmeticError('Different parity cohomology')
            change = unpacked(new['nonexactness_covectors'])*projection*unpacked(old['class_representatives'])
            if change.rank()!=h:
                raise ArithmeticError('Relabelled representatives do not span the direct cohomology')
            for kind in ('products','translations'):
                a,b = change*basis_matrix(old,kind),basis_matrix(new,kind)
                if a.ncols()!=b.ncols() or join(a,b).rank()!=a.ncols():
                    raise ArithmeticError('The transported dressing space differs')
        totals.update(stable_words=len(source),finite_dimension=finite.nrows(),native_differential_entries=len(old_d),
                      parity_sectors=2,classes=sum(s['cohomology'] for s in r['sectors']))


def run(repository,full,n,level,orbits):
    su=native(repository);counts=Counter();done=set()
    with ZipFile(full) as direct, ZipFile(orbits or full) as representatives:
        for name in direct.namelist():
            if name=='levels.json':continue
            w=tuple(map(int,Path(name).stem.split('-')))
            if 3*sum(w[:2])+2*sum(w[2:])!=level:continue
            if w in done or name!=f'su{n}/'+'-'.join(map(str,w))+'.json':raise ValueError('Unexpected ordinary charge')
            done.add(w);base=dominant(w);tag='-'.join(map(str,base))+'.json'
            parent=json.loads(representatives.read(tag if orbits else f'su{n}/'+tag));target=json.loads(direct.read(name))
            p=next(p for p in PERMUTATIONS if rename_weight(base,*p)==w)
            compare(su,parent,target,p,counts)
    return dict(colours=n,level=level,ordinary_charges=len(done),dominant_charges=len({dominant(w) for w in done}),
                classical_sha256=sha256(full.read_bytes()).hexdigest(),**counts)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repository',type=Path,required=True);p.add_argument('--full',type=Path,required=True)
    p.add_argument('--colours',type=int,choices=(3,4),required=True);p.add_argument('--level',type=int,required=True)
    p.add_argument('--orbits',type=Path);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();report=run(a.repository.resolve(),a.full,a.colours,a.level,a.orbits)
    a.out.write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report),flush=True)
