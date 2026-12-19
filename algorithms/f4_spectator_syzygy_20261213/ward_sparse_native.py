"""Exact incidence-ordered Ward row elimination, retaining the full native domain.

A row is selected by its smallest current support and a pivot column by its
current incidence. All operations are reversible row operations over Q;
pivot relations are solved in reverse *elimination* order, not index order.
Every original equation is checked after reconstruction. No projector.
"""
from fractions import Fraction as F
from collections import defaultdict
from heapq import heapify,heappop,heappush
from pathlib import Path
import argparse,gzip,hashlib,json,os
from flint import fmpq as Q

def q(x):
    return x if isinstance(x,Q) else Q(str(x))

def digest(rows):
    h=hashlib.sha256()
    for row in rows:
        h.update((json.dumps([[j,str(v)] for j,v in sorted(row.items()) if v],separators=(',',':'))+'\n').encode())
    return h.hexdigest()

def eliminate(rows):
    work=[{j:q(v) for j,v in r.items() if v} for r in rows]
    incidence=defaultdict(set)
    heap=[]
    for i,r in enumerate(work):
        if r:
            heap.append((len(r),i))
            for j in r:incidence[j].add(i)
    heapify(heap);active=len(heap);piv={};updates=0;peak=max((len(r) for r in work),default=0)
    while active:
        while heap:
            size,i=heappop(heap)
            if work[i] and len(work[i])==size:break
        else:raise AssertionError('lost active row')
        r=work[i]
        j=min(r,key=lambda k:(len(incidence[k]),r[k] not in (1,-1),k))
        v=r[j];p={k:x/v for k,x in r.items()}
        assert j not in piv and p[j]==1
        piv[j]=p
        for k in r:incidence[k].remove(i)
        work[i]={};active-=1
        affected=list(incidence[j])
        for a in affected:
            z=work[a];old=len(z);u=z[j]
            for k,x in p.items():
                existed=k in z
                w=z.get(k,0)-u*x
                if w:
                    z[k]=w
                    if not existed:incidence[k].add(a)
                elif existed:
                    del z[k];incidence[k].remove(a)
            assert j not in z
            updates+=1;peak=max(peak,len(z))
            if not z:active-=1
            elif len(z)!=old:heappush(heap,(len(z),a))
        assert not incidence[j]
        if len(heap)>4*active+8192:
            heap=[(len(z),a) for a,z in enumerate(work) if z];heapify(heap)
            assert len(heap)==active
        if len(piv)%5000==0:print('INCIDENCE_WARD',len(piv),active,updates,peak,flush=True)
    print('INCIDENCE_WARD_COMPLETE',len(piv),updates,peak,flush=True)
    return piv

def reconstruct(basis,rows,piv,free,expansions,values):
    assert len(values)==len(free) and all(len(v)==5 for v in values)
    vals={j:tuple(map(q,v)) for j,v in zip(free,values)}
    for i,row in reversed(list(piv.items())):
        assert row[i]==1 and i not in vals
        assert all(j in vals for j in row if j!=i)
        vals[i]=tuple(-sum(q(v)*vals[j][k] for j,v in row.items() if j!=i) for k in range(5))
    assert len(vals)==len(basis)
    for row in rows:
        assert all(sum(q(v)*vals[j][k] for j,v in row.items())==0 for k in range(5))
    return [tuple(F(str(sum(q(v)*vals[j][k] for j,v in row.items()))) for k in range(5)) for row in expansions]

def save(path,rows,piv):
    with gzip.open(path,'wt') as f:
        f.write(json.dumps({'rows':len(rows),'rows_sha256':digest(rows),'rank':len(piv)})+'\n')
        for i,r in piv.items():f.write(json.dumps([i,[[j,str(v)] for j,v in r.items()]],separators=(',',':'))+'\n')

def load(path,rows):
    with gzip.open(path,'rt') as f:
        h=json.loads(next(f));assert h['rows']==len(rows) and h['rows_sha256']==digest(rows)
        piv={}
        for line in f:
            i,r=json.loads(line);assert i not in piv
            piv[i]={j:Q(v) for j,v in r};assert len(piv[i])==len(r) and piv[i][i]==1
    assert len(piv)==h['rank']
    # The full triangular dependency graph is checked before any RHS evaluation.
    pending=set(piv)
    for i,row in reversed(list(piv.items())):
        pending.remove(i);assert not (set(row)-{i})&pending
    return piv

def install(m,cache=None):
    import matter_rhs_ward as ward
    m.eliminate=eliminate if cache is None else lambda rows:load(cache,rows)
    ward.reconstruct=reconstruct

def control():
    import random,tempfile
    rng=random.Random(20261217);checks=0
    for n in range(2,18):
        for trial in range(20):
            # Generate consistent literal systems with prescribed five RHS columns.
            rows=[{j:rng.randint(-3,3) for j in rng.sample(range(n),rng.randrange(1,min(n,5)+1))} for _ in range(n+3)]
            rows=[{j:v for j,v in r.items() if v} for r in rows]
            piv=eliminate(rows);free=[j for j in range(n) if j not in piv]
            # Independent natural-index exact elimination for rank.
            old={}
            for row in rows:
                r={j:F(v) for j,v in row.items()}
                while r:
                    j=min(r);u=r[j]
                    if j not in old:old[j]={k:v/u for k,v in r.items()};break
                    for k,v in old[j].items():
                        w=r.get(k,0)-u*v
                        if w:r[k]=w
                        elif k in r:del r[k]
            assert len(old)==len(piv)
            vals=[[F(rng.randint(-10,10),rng.randint(1,7)) for _ in range(5)] for _ in free]
            out=reconstruct(list(range(n)),rows,piv,free,[{j:1} for j in range(n)],vals)
            assert all(out[j]==tuple(v) for j,v in zip(free,vals))
            for row in rows:
                for k in range(5):
                    assert sum(v*out[j][k] for j,v in row.items())==0;checks+=1
            with tempfile.TemporaryDirectory() as d:
                path=Path(d)/'test.gz';save(path,rows,piv)
                assert load(path,rows)==piv
    print('EXACT_INDEPENDENT_CONTROL',320,checks,flush=True)

def native(label,output):
    import ACTUAL_TYPE_MATTER as m
    import matter_rhs_ward as ward
    install(m);t=tuple(-int(x) for x in label);matter=sorted(m.all_matter(t))
    basis,rows,piv,free,expansions,counts=ward.presentation(m,t,matter)
    save(output,rows,piv)
    assert load(output,rows)==piv
    print('COMPLETE_NATIVE_WARD',label,len(basis),len(rows),len(piv),len(free),len(matter),digest(rows),flush=True)
    # Verify five independent rational vectors of the triangular solution.
    # Actual RHS reconstructions will separately check every literal row.
    values=[[F((i+1)**(k+1),i+2) for k in range(5)] for i in range(len(free))]
    reconstruct(basis,rows,piv,free,expansions,values)
    print('NATIVE_EXACT_ROW_CHECKS',5*len(rows),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--label');p.add_argument('--output',type=Path);a=p.parse_args()
    if a.label:
        assert a.output;native(a.label,a.output)
    else:control()
