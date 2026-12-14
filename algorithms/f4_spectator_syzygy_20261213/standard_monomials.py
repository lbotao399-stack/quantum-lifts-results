"""Exact degree-two/three determinant straightening; no colour selection.

Columns are ordinary commuting determinant factors, each internally alternating.
The algorithm uses literal four-slot alternation and terminates in the full
standard-monomial basis. No projection or finite-colour identity is omitted.
"""
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations

def sign(w):
    if len(set(w)) != len(w):
        return 0
    return (-1)**sum(a>b for i,a in enumerate(w) for b in w[i+1:])

def add(out,k,v):
    if v:
        out[k]=out.get(k,0)+v
        if not out[k]: del out[k]

def canonical(words):
    s=1; cols=[]
    for w in words:
        t=sign(w)
        if not t: return (),0
        s*=t; cols.append(tuple(sorted(w)))
    return tuple(sorted(cols)),s

@cache
def straighten(cols):
    assert cols==tuple(sorted(cols)) and all(len(w)==3 and tuple(sorted(set(w)))==w for w in cols)
    for i in range(len(cols)-1):
        A,B=cols[i:i+2]
        r=next((j for j in range(3) if A[j]>B[j]),None)
        if r is None: continue
        tail=A[r:]; head=B[:r+1]; seq=tail+head
        assert len(seq)==4 and len(set(seq))==4
        n=len(tail); out={}
        for idx in combinations(range(4),n):
            if idx==tuple(range(n)): continue
            rest=tuple(j for j in range(4) if j not in idx)
            shuffle=(-1)**sum(a>b for a in idx for b in rest)
            z,s=canonical(cols[:i]+(A[:r]+tuple(seq[j] for j in idx),tuple(seq[j] for j in rest)+B[r+1:])+cols[i+2:])
            if not s: continue
            assert z<cols,(cols,z)
            for k,v in straighten(z).items(): add(out,k,-shuffle*s*v)
        return out
    return {cols:1}

@cache
def det(w):
    return {tuple(sorted((i,a) for i,a in enumerate(p))):sign(p) for p in permutations(w)}

def mul(a,b):
    z={}
    for k,v in a.items():
        for l,t in b.items(): add(z,tuple(sorted(k+l)),v*t)
    return z

@cache
def expansion(cols):
    if not cols: return {():1}
    return mul(expansion(cols[:-1]),det(cols[-1]))

def check():
    cols=list(combinations(range(6),3)); counts=[]
    for d in (2,3):
        n=terms=nonstandard=0; leading=set()
        for w in combinations_with_replacement(cols,d):
            lhs=expansion(w); rhs={}
            st=straighten(w)
            for k,v in st.items():
                assert all(all(a<=b for a,b in zip(x,y)) for x,y in zip(k,k[1:]))
                for m,t in expansion(k).items(): add(rhs,m,v*t)
            assert lhs==rhs,w
            n+=1;terms+=len(lhs);nonstandard+=st!={w:1}
            if st=={w:1}:
                diag=tuple(sorted((i,a) for q in w for i,a in enumerate(q)))
                assert diag in lhs and lhs[diag]==1
                assert diag==min(lhs)
                assert diag not in leading
                leading.add(diag)
        counts.append((d,n,nonstandard,len(leading),terms))
    return counts

if __name__=='__main__': print(check())
