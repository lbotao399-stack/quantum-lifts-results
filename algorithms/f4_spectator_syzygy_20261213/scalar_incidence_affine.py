"""Exact full scalar Ward kernel via incidence elimination, with reusable cache.
No native coordinate is removed: reverse substitution gives the full kernel.
The calling affine solver checks every original Ward and matter equation.
"""
import argparse,json,sys
from pathlib import Path
from fractions import Fraction as F
from flint import fmpq as Q
import ward_sparse_native as w

def kernel(rows,N,target,cache=None,write=False):
    if write:
        piv=w.eliminate(rows)
        assert len(piv)==target
        w.save(cache,rows,piv)
    else:
        piv=w.load(cache,rows)
    assert len(piv)==target
    free=[j for j in range(N) if j not in piv]
    assert len(free)==N-target
    V={j:{k:Q(1)} for k,j in enumerate(free)}
    for j,row in reversed(list(piv.items())):
        assert row[j]==1 and j not in V
        v={}
        for l,c in row.items():
            if l==j:continue
            for k,x in V[l].items():
                y=v.get(k,0)-c*x
                if y:v[k]=y
                elif k in v:del v[k]
        V[j]=v
    assert len(V)==N
    return free,V

def native_rows(rec):
    import ACTUAL_TYPE_MATTER as m
    t=tuple(-x for x in rec['terminal'])
    basis=sorted(m.triples(t));ix={q:i for i,q in enumerate(basis)}
    assert len(ix)==len(basis)==rec['scalar_standard_words']
    rows=[]
    for e,count in zip(m.data['raising'],rec['ward_source_counts']):
        pp=sorted(m.triples(m.minus(t,m.weights[e])))
        assert len(pp)==count[1]==len(set(pp))
        for q in pp:
            raw={}
            for j,w0 in enumerate(q):
                for w1,v in m.action(w0,e).items():
                    m.canonical_add(raw,q[:j]+(w1,)+q[j+1:],v)
            z=m.strow(raw);assert z==m.ward(q,e)
            rows.append({ix[k]:v for k,v in z.items()})
    assert len(rows)==sum(x[1] for x in rec['ward_source_counts'])
    return rows,len(basis)

def prepare(receipt,cache):
    rec=json.loads(receipt.read_text())
    assert rec['status']=='actual_rhs_assembled'
    rows,N=native_rows(rec)
    free,V=kernel(rows,N,rec['ward_rank'],cache,True)
    checks=0
    for row in rows:
        out={}
        for j,x in row.items():
            for k,v in V[j].items():
                z=out.get(k,0)+w.q(x)*v
                if z:out[k]=z
                elif k in out:del out[k]
        assert not out
        checks+=len(free)
    print('SCALAR_WARD_COMPLETE',N,len(rows),len(free),checks,w.digest(rows),flush=True)

def affine(receipt,output,cache):
    import ward_kernel_reconstruct as old
    import generalized_matter_affine as main
    def solve(rows,N,target):
        free,V=kernel(rows,N,target,cache,False)
        W={j:[V[j].get(k,Q(0)) for k in range(len(free))] for j in range(N)}
        return free,W,dict(method='exact incidence triangular cache; independent full rank review separate',
            rank=target,free_coordinates=free,rows_sha256=w.digest(rows),exact_original_row_checks=len(rows)*len(free))
    old.solve=solve
    sys.argv=[sys.argv[0],str(receipt),str(output)]
    main.main()

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['prepare','affine']);p.add_argument('receipt',type=Path);p.add_argument('cache',type=Path);p.add_argument('--output',type=Path);a=p.parse_args()
    if a.mode=='prepare':prepare(a.receipt,a.cache)
    else:
        assert a.output
        affine(a.receipt,a.output,a.cache)
