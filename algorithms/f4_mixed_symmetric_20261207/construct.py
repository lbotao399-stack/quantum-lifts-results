"""Exact mixed-ghost equations in the top symmetric powers of the native 26."""
import argparse
from collections import defaultdict
from functools import cache
from itertools import combinations_with_replacement, product
import gzip
from hashlib import sha256
import json
from math import gcd, lcm
from pathlib import Path
import sys

from flint import fmpq, fmpq_mat, fmpz_mat


def run(repository, native, degree):
    pins=json.loads(Path(__file__).with_name('INPUTS.json').read_bytes())
    for record in pins['native']:
        raw=(native/record['path']).read_bytes()
        if len(raw)!=record['bytes'] or sha256(raw).hexdigest()!=record['sha256']:
            raise ValueError('A pinned native input differs: '+record['path'])
    for path,digest in pins['repository_sha256'].items():
        if sha256((repository/path).read_bytes()).hexdigest()!=digest:
            raise ValueError('A pinned repository input differs: '+path)
    page = native / 'algorithms/dual_singlets_20261118/f4/j36_source/first_page'
    sys.path[:0] = [str(page.parent/'eight_albert_review'), str(page),
                   str(native/'algorithms/dual_singlets_20261118')]
    from colour import Colour, add, apply, compact
    from first_page_tower import Harmonics, Mixed
    from intermediate_rank import exchange_trace, tensor_multiplicity
    colour = Colour()
    harmonics = Harmonics(colour)
    native_path = repository/'algorithms/f4_resume_20261204/native26.json.gz'
    data = json.loads(gzip.decompress(native_path.read_bytes()))
    actions = [[{} for _ in range(26)] for _ in range(52)]
    for root, entries in enumerate(data['matrices']):
        for i,j,x in entries:
            actions[root][j][i] = int(x)
    weights = [tuple(actions[h][i].get(i,0) for h in range(4)) for i in range(26)]
    for h in range(4):
        assert all(set(actions[h][i]) <= {i} for i in range(26))
    for i in range(52):
        for j in range(i):
            for column in range(26):
                residual = {}
                for k,x in actions[j][column].items():
                    for row,y in actions[i][k].items(): add(residual,row,x*y)
                for k,x in actions[i][column].items():
                    for row,y in actions[j][k].items(): add(residual,row,-x*y)
                for k,z in colour.br[i][j].items():
                    for row,y in actions[k][column].items(): add(residual,row,-z*y)
                assert not compact(residual)
    print('native Lie representation checked',flush=True)

    # Solve the complete intertwining equations for the longest Weyl element.
    mirror_slots = [(i,j) for i in range(26) for j in range(26)
                    if all(a+b == 0 for a,b in zip(weights[i],weights[j]))]
    equations = defaultdict(dict)
    for column,(a,b) in enumerate(mirror_slots):
        for root in colour.data['raising']+colour.data['lowering']:
            other,scalar = colour.data['longest_weyl'][root]
            scalar = fmpq(scalar)
            for j in range(26):
                if b in actions[root][j]:
                    add(equations[root,a,j],column,actions[root][j][b])
            for i,x in actions[other][a].items():
                add(equations[root,i,b],column,-scalar*x)
    rows = []
    for row in equations.values():
        den=lcm(*(int(fmpq(x).denominator) for x in row.values()))
        rows.append([int(den*row.get(k,0)) for k in range(len(mirror_slots))])
    kernel,dim=fmpz_mat(rows).nullspace()
    assert dim == 1
    values=[int(kernel[k,0]) for k in range(len(mirror_slots))]
    divisor=gcd(*values)
    mirror=fmpq_mat(26,26)
    for (i,j),x in zip(mirror_slots,values):mirror[i,j]=fmpq(x,divisor)
    square=mirror*mirror
    assert all(square[i,j] == int(i==j) for i in range(26) for j in range(26))
    cubic_path=repository/'algorithms/f4_native_checkpoint_20261204/albert_bank/cubic.json'
    cubic=json.loads(cubic_path.read_bytes())['cubic']
    expected={(i,j,k):x for i,j,k,x in cubic}
    def cubic_image(matrix):
        out={}
        row_entries=[[(j,matrix[i,j]) for j in range(26) if matrix[i,j]] for i in range(26)]
        for i,j,k,x in cubic:
            for (a,u),(b,v),(c,w) in product(row_entries[i],row_entries[j],row_entries[k]):
                add(out,(a,b,c),x*u*v*w)
        return compact(out)
    image=cubic_image(mirror)
    if image != expected:
        mirror=-mirror
        assert cubic_image(mirror) == expected
    mirrored=[{i:mirror[i,j] for i in range(26) if mirror[i,j]} for j in range(26)]
    print('longest Weyl action fixed by invariant cubic',flush=True)

    @cache
    def act(root, monomial):
        out={}
        for position,i in enumerate(monomial):
            for j,x in actions[root][i].items():
                dest=tuple(sorted((*monomial[:position],j,*monomial[position+1:])))
                add(out,dest,x)
        return compact(out)

    @cache
    def casimir(monomial):
        out={}
        for (i,j),g in colour.inverse.items():
            for term,x in act(j,monomial).items():
                for dest,y in act(i,term).items():add(out,dest,g*x*y)
        return compact(out)

    @cache
    def reverse(monomial):
        out={():fmpq(1)}
        for k in monomial:
            nxt={}
            for term,x in out.items():
                for j,y in mirrored[k].items():add(nxt,tuple(sorted((*term,j))),x*y)
            out=compact(nxt)
        return out

    by_weight=defaultdict(list)
    for monomial in combinations_with_replacement(range(26),degree):
        weight=tuple(sum(weights[i][a] for i in monomial) for a in range(4))
        by_weight[weight].append(monomial)
    eigenvalue=degree*(degree+11)
    label=(0,0,0,degree)

    def seeds(i,j):
        left=colour.weight(harmonics.high[5][i]);right=colour.weight(harmonics.high[5][j])
        slots=by_weight[tuple(a-b for a,b in zip(left,right))]
        equations=defaultdict(dict)
        for column,monomial in enumerate(slots):
            vector=casimir(monomial).copy();add(vector,monomial,-eigenvalue)
            for dest,x in compact(vector).items():add(equations['Casimir',dest],column,x)
            for tag,roots,powers in [('raise',colour.data['raising'],harmonics.labels[5,j]),
                                     ('lower',colour.data['lowering'],harmonics.labels[5,i])]:
                for root,power in zip(roots,powers):
                    vector={monomial:1}
                    for _ in range(power+1):vector=apply(lambda term:act(root,term),vector)
                    for dest,x in vector.items():add(equations[tag,root,dest],column,x)
            if i==j:
                for dest,x in reverse(monomial).items():add(equations['exchange',dest],column,x)
                add(equations['exchange',monomial],column,-1)
        rows=[]
        for row in equations.values():
            den=lcm(*(int(fmpq(x).denominator) for x in row.values()))
            rows.append([int(den*row.get(k,0)) for k in range(len(slots))])
        matrix=fmpz_mat(rows) if rows else fmpz_mat(0,len(slots))
        kernel,dim=matrix.nullspace()
        assert (matrix*kernel).is_zero()
        result=[]
        for column in range(dim):
            values=[int(kernel[k,column]) for k in range(len(slots))];divisor=gcd(*values)
            result.append({m:x//divisor for m,x in zip(slots,values) if x})
        u,v=tuple(harmonics.labels[5,i]),tuple(harmonics.labels[5,j])
        copies=tensor_multiplicity(u,v,label)
        if i==j:copies=(copies+exchange_trace(u,label))//2
        assert len(result)==copies,(i,j,len(result),copies,len(slots))
        print('seed',degree,i,j,'weight slots',len(slots),'multiplicity',copies,flush=True)
        return result

    class Descent(Mixed):
        def __init__(self):
            self.c,self.H,self.n=colour,harmonics,5
            self.high_weight={5:[colour.weight(h) for h in harmonics.high[5]]}
            self.low_weight={5:[colour.weight(harmonics.low[5,i]) for i in range(2)]}
            self.vectors={(i,j):{} for i in range(2) for j in range(2)}
        def add_action(self,out,root,vector,factor):
            for (column,monomial),x in vector.items():
                for dest,y in act(root,monomial).items():add(out,(column,dest),factor*x*y)
    model=Descent();columns=[]
    for i in range(2):
        for j in range(i+1):
            for vector in seeds(i,j):
                column=len(columns)
                columns.append(dict(ghosts=[i,j],weight=label,seed=[[*m,int(x)] for m,x in sorted(vector.items())]))
                model.vectors[i,j].update({(column,m):x for m,x in vector.items()})
                if i!=j:
                    phase=harmonics.phase[5,j]/harmonics.phase[5,i]
                    for m,x in vector.items():
                        for dest,s in reverse(m).items():add(model.vectors[j,i],(column,dest),phase*s*x)
    rows={}
    for root in range(52):
        for (column,monomial),x in model.test(0,0,root).items():
            add(rows.setdefault((root,*monomial),{}),column,x)
        print('mixed root',degree,root,'rows',len(rows),flush=True)
    entries=[]
    for key,row in sorted(rows.items()):
        den=lcm(*(int(fmpq(x).denominator) for x in row.values()))
        entries.append([*key,den,[int(den*row.get(k,0)) for k in range(len(columns))]])
    matrix=fmpz_mat([x[-1] for x in entries])
    kernel,dim=matrix.nullspace()
    assert (matrix*kernel).is_zero()
    generators=[]
    for j in range(dim):
        values=[int(kernel[i,j]) for i in range(len(columns))]
        divisor=gcd(*values)*(1 if next(x for x in values if x)>0 else -1)
        generators.append([x//divisor for x in values])
    assert len(columns)-dim==matrix.rank()
    return dict(schema='f4-mixed-symmetric26-v1',degree=degree,scalar='symmetric26',
                native_sha256=sha256(native_path.read_bytes()).hexdigest(),
                cubic_sha256=sha256(cubic_path.read_bytes()).hexdigest(),
                mirror=[[i,j,str(mirror[i,j])] for i in range(26) for j in range(26) if mirror[i,j]],
                columns=columns,rows=entries,
                types=[dict(weight=label,eigenvalue=eigenvalue,start=0,stop=len(columns),
                            rank=len(columns)-dim,free=dim,rational_kernel=generators)])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repository',type=Path,required=True)
    p.add_argument('--native',type=Path,required=True)
    p.add_argument('--degree',type=int,choices=range(2,7),required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out',type=Path)
    mode.add_argument('--verify',type=Path)
    a=p.parse_args()
    result=run(a.repository.resolve(),a.native.resolve(),a.degree)
    raw=(json.dumps(result,separators=(',',':'))+'\n').encode()
    if a.out:
        a.out.write_bytes(gzip.compress(raw,mtime=0) if a.out.suffix=='.gz' else raw)
    else:
        expected=a.verify.read_bytes()
        if a.verify.suffix=='.gz':expected=gzip.decompress(expected)
        if raw!=expected:raise ArithmeticError('The rational mixed-ghost certificate differs')
    print(json.dumps(result['types']),flush=True)
