"""Independent exact review. No import or execution of the production module."""
import json
import math
from functools import lru_cache
from pathlib import Path
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from collections import Counter

here=Path(__file__).resolve().parent

def parity(t):return (t.count("L")+t.count("l"))&1

# SU(4) Fierz recursion. Each contraction carries an extra 4 to stay integral.
@lru_cache(maxsize=30000)
def rotate(t):
    s=1; w=t
    for i in range(1,len(t)):
        v=t[i:]+t[:i]
        k=-1 if not parity(t) and parity(t[:i]) else 1
        if v<w:w,s=v,k
        elif v==w and k!=s:s=0
    return w,s

def fold(words):
    s=1; out=[]
    for tr in words:
        if not tr:s*=4; continue
        if len(tr)==1:return 0,()
        w,q=rotate(tr)
        if not q:return 0,()
        s*=q
        at=len(out)
        while at and out[at-1]>w:
            if parity(w) and parity(out[at-1]):s=-s
            at-=1
        if at and out[at-1]==w and parity(w):return 0,()
        out.insert(at,w)
    return s,tuple(out)

def reduce_traces(traces):
    c,w=fold(traces)
    return c*eval_join(w) if c else 0

@lru_cache(maxsize=150000)
def eval_join(tr):
    if not tr:return 1
    # Prefer the less numerous odd letters for branching.
    pick="L" if "L" in "".join(tr) else "X"
    i=next(j for j,t in enumerate(tr) if pick in t)
    t=tr[i]
    j=t.index(pick)
    coeff=(-1)**(sum(map(parity,tr[:i]))*parity(t)+parity(t[:j])*parity(t[j:]))
    u=t[j+1:]+t[:j]
    rest=tr[:i]+tr[i+1:]
    res=0
    for k,ch in enumerate(u):
        if ch==pick.lower():
            v,w=u[:k],u[k+1:]
            res+=(-1)**(parity(ch)*parity(v))*(4*reduce_traces((v,w)+rest)-reduce_traces((v+w,)+rest))
    for ix,t in enumerate(rest):
        for k,ch in enumerate(t):
            if ch==pick.lower():
                v=t[k+1:]+t[:k]
                phase=(-1)**(parity(t)*sum(map(parity,rest[:ix]))+parity(t[:k])*parity(t[k:])+parity(ch)*parity(u))
                tail=rest[:ix]+rest[ix+1:]
                res+=phase*(4*reduce_traces((u+v,)+tail)-reduce_traces((u,v)+tail))
    return coeff*res

def wick(u,v):
    r=tuple(t[::-1].lower() for t in v[::-1])
    return F(reduce_traces(u+r),4**sum(map(len,u)))

def read(name):return json.loads((here/(name+".json")).read_text())

def dimensions():
    # Weyl integration for SU(4): keep the constant term of the full
    # alternating root product, divide by |S4|. The two fields have the
    # same adjoint but different statistics.
    roots=[tuple(int(i==k)-int(j==k) for k in range(4)) for i in range(4) for j in range(4) if i!=j]
    d={(0,0,0,0):1}
    def add(u,v,k=1):return tuple(x+k*y for x,y in zip(u,v))
    for r in roots:
        f=Counter(d)
        for x,t in d.items():f[add(x,r)]-=t
        d={k:v for k,v in f.items() if v}
    def character(cap,fermion):
        vals=[Counter() for _ in range(cap+1)]
        vals[0][(0,0,0,0)]=1
        for r in roots+[(0,0,0,0)]*3:
            for m in range(cap,0,-1):
                for k in range(1,(1 if fermion else m)+1):
                    for x,t in vals[m-k].items():vals[m][add(x,r,k)]+=t
        return vals
    w=character(3,True); x=character(6,False)
    dims={}
    for a in range(4):
        dual=Counter()
        for r,t in d.items():
            for y,c in w[a].items():dual[add(r,y)]+=c*t
        for n in range(7):
            total=sum(k*dual[tuple(-i for i in z)] for z,k in x[n].items())
            assert total%24==0
            dims[a,n]=total//24
    return dims

def det(A):
    work=[list(row) for row in A]; f=F(1)
    for i in range(len(A)):
        p=work[i][i]
        assert p>0
        f*=p
        for j in range(i+1,len(A)):
            q=work[j][i]/p
            if q:
                for k in range(i+1,len(A)):work[j][k]-=q*work[i][k]
    return str(f)

def check_slots(a,n):
    slots=[]
    for s in [0,1,-1]:
        cand=[]
        for L in range(2*n+3*a+3):
            for B in range(n+1):
                A=a+B
                t=s+L-A-B
                if t<0 or 2*(A+B)+t+L!=2*n+3*a-s:continue
                for i in range(t+1):
                    for j in range(t-i+1):
                        flavor=(i,j,t-i-j)
                        if tuple(L-t+2*k for k in flavor)==(2*n+a-s,a-s,a-s):
                            cand.append((A,B,*flavor,L))
        assert cand==([(a,0,n,0,0,n+a-s)] if n+a>=s else [])
        slots.extend(cand)
    # At order r>0 the incoming and outgoing formal slots require
    # B=-r and n2=-r respectively. No tail is left.
    return len(slots)

def check_sources(row,basis,W):
    a,n=row["a"],row["n"]
    src=row["sources"]
    assert len(src)==len(row["boundary"])==len(set(map(tuple,src)))
    # As a second construction, replace every adjacent ordered pair in
    # every raw word, even cyclically zero targets, before canonicalizing
    # the untouched spectator traces.
    source_space=set()
    atom=set()
    for k in range(2,a+n+1):
        for letters in product("XL",repeat=k):
            f="".join(letters)
            if f.count("L")<=a and f.count("X")<=n:
                s,t=rotate(f)
                if t:atom.add(s)
    def tails(w,subs,a0,n0):
        if a0==0 and n0==0:
            yield w
        for j,g in enumerate(subs):
            if g.count("L")<=a0 and g.count("X")<=n0:
                if parity(g) and g in w:continue
                yield from tails(w+(g,),subs[j:],a0-g.count("L"),n0-g.count("X"))
    assert list(sorted(tails((),sorted(atom),a,n)))==basis
    for k in range(3,a+n+1):
        for letters in product("LX",repeat=k):
            head="".join(letters[:2])
            if head=="XX":continue
            r="".join(letters)
            m=a-r.count('L'); b=n-r.count('X')
            if min(m,b)<0: continue
            for tail in tails((),sorted(atom),m,b):
                source_space.add((("DL" if head=="LL" else "DX"),r[2:],*tail))
    assert source_space==set(map(tuple,src))
    vectors=[]
    for j,(tag,stem,*tail) in enumerate(src):
        d=Counter()
        for t,value in ([("LL",1)] if tag=="DL" else [("XL",-1),("LX",1)]):
            s,v=fold((t+stem,*tail))
            if s:d[str(basis.index(v))]+=s*value
        assert {i:c for i,c in d.items() if c}==row["boundary"][j]
        vectors.append({int(i):c for i,c in d.items() if c})
    def pair(u,v):
        return sum((c*e*W[i][j] for i,c in u.items() for j,e in v.items()),F(0))
    piv=[vectors[i] for i in row["independent_boundaries"]]
    # Check all source vectors against every proposed harmonic state.
    labels=row["labels"]
    H=[]
    for j,label in enumerate(labels):
        s,v=fold(raw(label))
        h={basis.index(v):s}
        assert [F(line[j]) for line in row["harmonic"]]==[h.get(k,0) for k in range(len(basis))]
        assert all(pair(h,u)==0 for u in vectors)
        H.append(h)
    g=[[pair(u,v) for v in H] for u in H]
    assert [[str(t) for t in z] for z in g]==row["gram"]
    assert row["loss"]==[["0"]*len(labels) for _ in labels]
    assert len(piv)+len(H)==row["rank"]
    return det([[pair(u,v) for v in piv] for u in piv]), det(g)

def raw(label):
    return tuple(dict(zip("234ABC",("XX","XXX","XXXX","LX","LXX","LXXX")))[j] for j in label)

def main():
    dim=dimensions()
    totals=Counter()
    checks=[]
    lab={}
    for i in range(4):
        for j in range(3):
            for k in range(2):
                for bits in ("","A","B","C","AB","AC","BC","ABC"):
                    u="2"*i+"3"*j+"4"*k+bits
                    n="".join(raw(u)).count("X")
                    if n<=6:lab[u]=(len(bits),n)
    sections=read("sectors")
    assert [(s['a'],s['n']) for s in sections]==list(product(range(4),range(7)))
    for row in sections:
        a,n=row['a'],row['n']
        totals['kinematic_slots']+=check_slots(a,n)
        assert dim[a,n]==row["rank"]
        assert sorted(u for u,c in lab.items() if c==(a,n))==row['labels']
        basis=list(map(tuple,row["traces"]))
        W=[[wick(u,v) for v in basis] for u in basis]
        assert [[str(t) for t in line] for line in W]==row['raw_gram']
        assert W==[list(t) for t in zip(*W)]
        db,dh=check_sources(row,basis,W)
        checks.append([a,n,dim[a,n],len(row['independent_boundaries']),db,dh])
        totals.update(traces=len(basis),native_entries=len(basis)**2,finite=dim[a,n],
                      source_columns=len(row['sources']),relations=len(basis)-dim[a,n],
                      boundary=len(row['independent_boundaries']),survivors=len(row['labels']))
    for table,arity in [("products",2),("associativity",3)]:
        records=read(table)
        valid={keys for keys in product(lab,repeat=arity)
                if sum(lab[x][0] for x in keys)<=3 and sum(lab[x][1] for x in keys)<=6}
        assert len(valid)==len(records) and valid==set(tuple(r[:arity]) for r in records)
        for r in records:
            sl,w=fold(raw("".join(r[:arity])))
            s,v=r[arity:]
            sr,t=fold(raw(v))
            assert (sl==s==0 and not v) or (v in lab and sl==s*sr and w==t and sl)
            if s:
                totals[table+"_nonzero"]+=1
                for z in lab:
                    if lab[z]==lab[v]:
                        assert wick(raw("".join(r[:arity])),raw(z))==s*wick(raw(v),raw(z))
                        totals["radial_checks"]+=1
            totals[table]+=1
    # Explicitly check the four prospectively declared outcomes.
    outcomes={}
    for v in ("AB","AC","BC","ABC"):
        n=wick(raw(v),raw(v)); assert n>0
        outcomes[v]=str(n)
    mixed=wick(raw("2AB"),raw("BC"))
    assert wick(raw("2AB"),raw("2AB"))*F(outcomes["BC"])>mixed**2
    print(json.dumps(dict(totals=totals,blocks_a_n_dimension_boundary_boundaryDet_harmonicDet=checks,
       verified_norms=outcomes,mixed_2AB_BC=str(mixed),ancillary_positive_loss_prediction=False),
       sort_keys=True,indent=2))

if __name__=="__main__":main()
