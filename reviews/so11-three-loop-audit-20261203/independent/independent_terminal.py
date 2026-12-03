"""Independent exact terminal-sector audit for the SO(11), j=36 claim.

No imports from the repository's word, Q0, homotopy or enumeration engines.
Uses defining antisymmetric matrices, graded cyclicity/reversal, and divided
second jets Q(u)=--, Q(v)=-+ + +-, Q(w)=++ as specified by the input convention.
"""
from collections import defaultdict, Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import json, hashlib, argparse, time

# Keys exactly follow the source's divided-jet coordinates, solely to compare
# its supplied columns with the independently reconstructed differential.
KEY = {'-':(0,1), '+':(1,0), 'u':(0,2), 'v':(1,1), 'w':(2,0)}
Q = {'u':(('-', '-'),), 'v':(('-', '+'), ('+', '-')), 'w':(('+', '+'),)}

def wordkey(w): return tuple(KEY[c] for c in w)

@lru_cache(None)
def trace_canon(w, orthogonal=True):
    """Dihedral orbit with exact Grassmann signs; all current letters odd."""
    n=len(w)
    if n < 2: return 0, ()
    possibilities={}
    variants=((w,1), (w[::-1],(-1)**(n*(n+1)//2))) if orthogonal else ((w,1),)
    for row,reverse_sign in variants:
        for k in range(n):
            v=row[k:]+row[:k]
            s=reverse_sign*(-1)**(k*(n-k))
            possibilities.setdefault(v,set()).add(s)
    best=min(possibilities,key=wordkey)
    signs=possibilities[best]
    return (next(iter(signs)),best) if len(signs)==1 else (0,())

@lru_cache(None)
def canon(traces,orthogonal=True):
    sign=1; out=[]
    for tr in traces:
        s,t=trace_canon(tr,orthogonal)
        if not s:return 0,()
        sign*=s;out.append(t)
    for i,a in enumerate(out):
        for b in out[i+1:]:
            if len(a)%2 and len(b)%2:
                if a==b:return 0,()
                if wordkey(a)>wordkey(b):sign=-sign
    return sign,tuple(sorted(out,key=wordkey))

def binary_words(a,b):
    n=a+b
    for locations in combinations(range(n),a):
        loc=set(locations)
        yield tuple('+' if i in loc else '-' for i in range(n))

@lru_cache(None)
def pure_types(a,b,orthogonal):
    rows=set()
    for x in range(a+1):
        for y in range(b+1):
            if x+y<2:continue
            for w in binary_words(x,y):
                s,t=trace_canon(w,orthogonal)
                if s:rows.add(t)
    return tuple(sorted(rows,key=wordkey))

@lru_cache(None)
def pure_multitraces(a,b,orthogonal=True):
    types=pure_types(a,b,orthogonal)
    weights=[(t.count('+'),t.count('-')) for t in types]
    out=[]
    def visit(start,x,y,rows):
        if not x and not y:out.append(rows);return
        for i in range(start,len(types)):
            u,v=weights[i]
            if u<=x and v<=y:
                visit(i+(len(types[i])%2),x-u,y-v,rows+(types[i],))
    visit(0,a,b,())
    assert len(out)==len(set(out))
    return tuple(out)

def all_primitives():
    """Every invariant monomial with one second jet at total degree (6,6)."""
    rows=set()
    for symbol in 'uvw':
        a,b=6-KEY[symbol][0],6-KEY[symbol][1]
        for x in range(a+1):
            for y in range(b+1):
                if x+y<1:continue  # trace of a single Lie-algebra element is zero
                for tail in binary_words(x,y):
                    # Unique second jet permits rotating this trace to put it first.
                    s,tr=trace_canon((symbol,)+tail)
                    if not s:continue
                    for rest in pure_multitraces(a-x,b-y):
                        sg,w=canon((tr,)+rest)
                        if sg:rows.add(w)
    return sorted(rows,key=lambda w:tuple(map(wordkey,w)))

def differential(w):
    out=defaultdict(Fraction); parity=0
    for i,tr in enumerate(w):
        for j,symbol in enumerate(tr):
            for replacement in Q.get(symbol,()):
                sg,t=canon(w[:i]+(tr[:j]+replacement+tr[j+1:],)+w[i+1:])
                if sg:out[t]+=(-1)**parity*sg
            parity+=1
    return {w:c for w,c in out.items() if c}

def add_scaled(dest,other,c):
    for k,v in other.items():
        dest[k]=dest.get(k,Fraction())+c*v
        if not dest[k]:del dest[k]

def encode(w):return [''.join(t) for t in w]
def decode(w):return tuple(tuple(t) for t in w)

def main(exported=None):
    start=time.time()
    cyclic=pure_multitraces(6,6,False)
    target=tuple(('-', '+') for _ in range(6))
    basis=pure_multitraces(6,6)
    images={canon(w)[1] for w in cyclic if canon(w)[0]}
    assert images==set(basis)
    index={w:i for i,w in enumerate(basis)}
    primitives=all_primitives()
    pivots={};selected=[];nnz=0
    for j,w in enumerate(primitives):
        d=differential(w);nnz+=len(d)
        assert target not in d
        assert all(v in index for v in d)
        vector={index[v]:c for v,c in d.items()}
        chain={j:Fraction(1)}
        while vector:
            p=min(vector)
            if p not in pivots:
                a=vector[p]
                vector={k:v/a for k,v in vector.items()}
                chain={k:v/a for k,v in chain.items()}
                pivots[p]=(vector,chain);selected.append(j)
                break
            a=vector[p]
            v,h=pivots[p]
            add_scaled(vector,v,-a);add_scaled(chain,h,-a)
    assert len(pivots)==len(basis)-1
    assert set(range(len(basis)))-set(pivots)=={index[target]}
    homotopy=[]
    for i,w in enumerate(basis):
        vector={} if w==target else {i:Fraction(1)}
        h={}
        while vector:
            p=min(vector);a=vector[p]
            v,c=pivots[p]
            add_scaled(vector,v,-a);add_scaled(h,c,a)
        check={}
        for j,c in h.items():add_scaled(check,differential(primitives[j]),c)
        assert check==({} if w==target else {w:1})
        homotopy.append({'word':encode(w),'section':int(w==target),
                         'h':[[str(c),encode(primitives[j])] for j,c in sorted(h.items())]})
    imported=0;imported_support=set()
    if exported:
        data=json.loads(Path(exported).read_text())
        assert {decode(c['word']) for c in data['columns']}==set(basis)
        for col in data['columns']:
            w=decode(col['word']);image={}
            for c,p in col['h']:
                p=decode(p);imported_support.add(p)
                assert p in set(primitives)
                add_scaled(image,differential(p),Fraction(c))
            expected={w:Fraction(1)}
            add_scaled(expected,{target:Fraction(1)},-col['section'])
            assert image==expected
            imported+=1
    result={'status':'PASS','arithmetic':'exact rational','independent_engine':True,
            'cyclic_words':len(cyclic),'orthogonal_words':len(basis),
            'complete_one_second_jet_source_words':len(primitives),
            'Q0_nonzero_entries':nnz,'Q0_rank':len(pivots),
            'stable_cohomology_dimension':len(basis)-len(pivots),
            'source_export_columns_checked':imported,
            'source_export_primitive_support':len(imported_support),
            'target':encode(target),'seconds':round(time.time()-start,3),
            'scope':'Full stable pure-gaugino trace sector and one-second-jet predecessor; finite-colour relation absence is a separate input.'}
    Path(__file__).with_name('independent_terminal_result.json').write_text(json.dumps(result,indent=2)+'\n')
    Path(__file__).with_name('independent_terminal_homotopy.json').write_text(json.dumps(homotopy,separators=(',',':'))+'\n')
    print(json.dumps(result),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--exported');args=p.parse_args()
    main(args.exported)
