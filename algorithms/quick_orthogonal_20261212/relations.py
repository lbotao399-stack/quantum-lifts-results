"""Native marked Pfaffian blocks with Cartesian and graded conventions separated."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from math import factorial,prod
import ctypes as c
from pathlib import Path

@lru_cache(None)
def orbit(t):
    return len({s[i:]+s[:i] for s in (t,t[::-1]) for i in range(len(t))})

@lru_cache(None)
def convert(m,comm,closed):
    pure=(1,1,0,0,0) if comm else (4,3)
    den=1
    if closed:
        if pure not in m:return bytes(32),F()
        p=m.index(pure);m=m[:p]+m[p+1:]
        if comm:den=-1
    den*=prod(factorial(n) for n in Counter(m).values())
    buff=bytearray()
    if comm:
        den*=24**len(m)
        for a,b,x,y,z in m:
            buff.extend((a+b+x+y+z,));buff.extend([0]*x+[1]*y+[2]*z+[3]*a+[4]*b)
        scale=F(1,den)
    else:
        for t in m:buff.extend([len(t),*t])
        scale=F(prod(orbit(t) for t in m),den*prod(2*len(t) for t in m))
    return bytes([len(buff)])+bytes(buff)+bytes(31-len(buff)),scale

def calculate(basis,dual):
    from orthogonal_glueball_second_sources import Relation,specs
    so=c.CDLL(str(Path(__file__).with_name('libpaths.so')))
    so.relations.restype=None
    allspec=list(specs(6))
    signed=[(tuple(map(tuple,w)),F(v)) for w,v in dual['scores']]
    buffers={}
    for closed in (False,True):
        inputs=[convert(m,True,closed) for m in basis]+[convert(w,False,closed) for w,v in signed]
        labels=b''.join(q[0] for q in inputs)
        coeffs=[v for x,v in inputs]
        for i,(_,w) in enumerate(signed,len(basis)):coeffs[i]*=w
        buffers[closed]=labels,coeffs
    rows=[];scores=[];reduced={}
    for spec in allspec:
        directions=list(spec["indices"] if len(spec["indices"])==0 or spec["pattern"]!=("pms",) else ())
        sig=1
        for v in (spec["plus"],spec["minus"]):
            if len(v)==2:
                missing=3-sum(v);sig*=(-1)**missing;directions.append(missing)
        if spec["pattern"]==("pms",):
            a,b=spec["indices"];amp=int(a==b)
        elif directions:
            a,b=directions;amp=sig*((1,0,0),(0,0,2),(0,2,0))[a][b]
        else:amp=1
        if not amp:
            rows.append([F()]*len(basis));scores.append(F());continue
        if spec["pattern"] in reduced:
            j,r0=reduced[spec["pattern"]];factor=F(amp,r0)
            rows.append([factor*x for x in rows[j]]);scores.append(factor*scores[j]);continue
        reduced[spec["pattern"]]=len(rows),amp
        r=Relation(6,spec)
        assert r.pf_degree>11
        cat=[i for w,edges in r.catalog.items() for e in edges for i in (len(w),*w,*([0]*(3-len(w))),*e)]
        sign=(-1)**(r.mask.bit_count()*(r.mask.bit_count()-1)//2)
        proj=[u for d,k in r.project.weights.items() for u in (r.mask+256*r.used+1024*d,sign*k)]
        labels,coefs=buffers[r.closed]
        ans=(c.c_longlong*len(coefs))()
        so.relations(len(cat)//9,(c.c_int*len(cat))(*cat),len(proj)//2,(c.c_longlong*len(proj))(*proj),
                     len(coefs),labels,len(basis),ans)
        values=[v*k if v else F() for v,k in zip(ans,coefs)]
        rows.append(values[:len(basis)]);scores.append(sum(values[len(basis):]))
        r.clear()
    return allspec,rows,scores
