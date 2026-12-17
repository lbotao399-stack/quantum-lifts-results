"""Memory-bounded exact continuation of the full native Ward elimination.

At a fixed pivot boundary, stop updating all residual rows simultaneously.
Process those same rows one at a time. Every newly stored pivot is an
exact row combination of the input; every discarded zero has a literal
elimination proof. No restriction of the coordinate domain.
"""
from collections import defaultdict
from heapq import heapify,heappop,heappush
import argparse
from pathlib import Path
import ward_sparse_native as base

def finish(work, incidence, piv):
    # Static order for remaining coordinates, not a restriction.
    counts={j:len(s) for j,s in incidence.items() if s}
    incidence.clear()
    order=sorted((i for i,r in enumerate(work) if r),key=lambda i:(len(work[i]),i))
    serial={}
    updates=0; peak=0
    for step,i in enumerate(order):
        r=work[i];work[i]=None
        while r:
            # Previously stored residual pivots must be eliminated in their
            # actual insertion order: later pivots have no earlier pivot.
            used=[j for j in r if j in serial]
            if not used:
                j=min(r,key=lambda k:(counts[k],r[k] not in (1,-1),k))
                v=r[j];p={k:x/v for k,x in r.items()}
                assert j not in piv and p[j]==1
                serial[j]=len(serial);piv[j]=p
                break
            j=min(used,key=serial.__getitem__);u=r[j]
            for k,x in piv[j].items():
                w=r.get(k,0)-u*x
                if w:r[k]=w
                elif k in r:del r[k]
            assert j not in r
            updates+=1;peak=max(peak,len(r))
        if (step+1)%10000==0:
            print('STREAM_WARD',step+1,len(order),len(piv),updates,peak,flush=True)
    print('STREAM_WARD_COMPLETE',len(order),len(piv),updates,peak,flush=True)
    return piv

def eliminate(rows, switch=390000):
    q=base.q
    work=[{j:q(v) for j,v in r.items() if v} for r in rows]
    incidence=defaultdict(set);heap=[]
    for i,r in enumerate(work):
        if r:
            heap.append((len(r),i))
            for j in r:incidence[j].add(i)
    heapify(heap);active=len(heap);piv={};updates=0
    while active:
        if len(piv)>=switch:
            print('STREAM_SWITCH',len(piv),active,updates,flush=True)
            heap.clear()
            return finish(work,incidence,piv)
        while heap:
            size,i=heappop(heap)
            if work[i] and len(work[i])==size:break
        else:raise AssertionError('lost active row')
        r=work[i];j=min(r,key=lambda k:(len(incidence[k]),r[k] not in (1,-1),k))
        v=r[j];p={k:x/v for k,x in r.items()}
        assert j not in piv and p[j]==1
        piv[j]=p
        for k in r:incidence[k].remove(i)
        work[i]={};active-=1
        for a in list(incidence[j]):
            z=work[a];old=len(z);u=z[j]
            for k,x in p.items():
                existed=k in z;w=z.get(k,0)-u*x
                if w:
                    z[k]=w
                    if not existed:incidence[k].add(a)
                elif existed:
                    del z[k];incidence[k].remove(a)
            assert j not in z
            updates+=1
            if not z:active-=1
            elif len(z)!=old:heappush(heap,(len(z),a))
        assert not incidence[j];del incidence[j]
        if len(heap)>4*active+8192:
            heap=[(len(z),a) for a,z in enumerate(work) if z];heapify(heap)
            assert len(heap)==active
        if len(piv)%5000==0:print('PREFIX_WARD',len(piv),active,updates,flush=True)
    return piv

def control():
    from fractions import Fraction as F
    import random
    rng=random.Random(17122026);checks=0;residuals=0
    for n in range(2,21):
        for trial in range(15):
            rows=[{j:rng.randint(-3,3) for j in rng.sample(range(n),rng.randrange(1,min(n,7)+1))} for _ in range(n+4)]
            rows=[{j:v for j,v in r.items() if v} for r in rows]
            ref={}
            for row in rows:
                r={j:F(v) for j,v in row.items()}
                while r:
                    j=min(r);u=r[j]
                    if j not in ref:
                        ref[j]={k:v/u for k,v in r.items()};break
                    for k,v in ref[j].items():
                        w=r.get(k,0)-u*v
                        if w:r[k]=w
                        elif k in r:del r[k]
            for boundary in (0,n//3,2*n//3,n+1):
                piv=eliminate(rows,boundary);free=[j for j in range(n) if j not in piv]
                assert len(piv)==len(ref)
                values=[[F(rng.randint(-10,10),rng.randint(1,7)) for _ in range(5)] for j in free]
                out=base.reconstruct(list(range(n)),rows,piv,free,[{j:1} for j in range(n)],values)
                assert all(out[j]==tuple(v) for j,v in zip(free,values))
                for row in rows:
                    for k in range(5):
                        assert sum(v*out[j][k] for j,v in row.items())==0
                        residuals+=1
                checks+=1
    print('STREAM_INDEPENDENT_CONTROL',checks,residuals,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--label');p.add_argument('--output',type=Path);p.add_argument('--switch',type=int,default=390000);a=p.parse_args()
    if a.label:
        assert a.output
        base.eliminate=lambda rows:eliminate(rows,a.switch)
        base.native(a.label,a.output)
    else:control()
