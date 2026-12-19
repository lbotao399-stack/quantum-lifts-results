"""Independent exact native replay of the actual prescribed scalar trace.

Use a full weight-zero symmetric-pair linear solve for the first Ward
particular tensor, and move the Casimir powers to the *dual* input
pair before constructing the invariant matter sources. Recover the old
lowest-line convention from the actual original C++ construction and
authenticate every scalar coefficient in qx/0000. No projector, new
source restriction, or ledger change.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import argparse, json, os, subprocess, sys

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'f4_seventh_extension_20261212'
sys.path.insert(0,str(OLD))
from prepare import read_native, c
N=range(52)
P=list(product(N,repeat=2))
data=read_native()
B=c.metric
D={k:int(2*v) for k,v in c.inverse.items()}
assert all(2*c.inverse[k]==v for k,v in D.items())
dual=[[(j,v) for (i,j),v in D.items() if i==a] for a in N]
br=c.br

def add(r,k,v):
    if v:
        r[k]+=v
        if not r[k]:del r[k]

def signed(x):
    if len(set(x))!=len(x):return (),0
    return tuple(sorted(x)),(-1)**sum(a>b for i,a in enumerate(x) for b in x[i+1:])

def put(r,w,v):
    t,s=signed(w)
    add(r,t,v*s)

@lru_cache(None)
def split(a,b):
    # Four times the original bracket transpose; use the reverse
    # pairing formula, not the producer's forward delta assembly.
    z=Counter()
    for i,j in combinations(N,2):
        v=sum(B.get((a,h),0)*x for h,x in br[i][j].items())
        if v:
            for p,u in dual[i]:
                for q,w in dual[j]:
                    put(z,(p,q,b),v*u*w)
    return dict(z)

@lru_cache(None)
def merge(t):
    a,b,d=t
    r=Counter()
    for i,j,k in ((a,b,d),(b,d,a),(d,a,b)):
        for h,v in br[i][j].items():add(r,(h,k),v)
    return dict(r)

@lru_cache(None)
def omega(a,b):
    # Twice the ordered native fan, index contractions independently.
    z=Counter()
    for (i,j),d in D.items():
        for u,x in br[i][a].items():
            for v,y in br[j][b].items():add(z,(u,v),d*x*y)
    return dict(z)

@lru_cache(None)
def cas(a,b):
    z=Counter(omega(a,b))
    add(z,(a,b),36)
    return dict(z)

def weight(w):return tuple(sum(c.weights[i][k] for i in w) for k in range(4))

def solve(A,B):
    n=len(A); a=[[Q(x) for x in row]+[Q(v) for v in rhs] for row,rhs in zip(A,B)]
    for i in range(n):
        j=next(j for j in range(i,n) if a[j][i])
        a[i],a[j]=a[j],a[i]
        d=a[i][i];a[i]=[v/d for v in a[i]]
        for j in range(n):
            if j!=i and a[j][i]:
                d=a[j][i];a[j]=[u-d*v for u,v in zip(a[j],a[i])]
    return [r[n:] for r in a]

def old_lowest(work,packet):
    # The original lowest-line generator only solves literal lowering
    # equations here; no historical isotypic or cochain projection is called.
    source=work/'lowest.cpp'
    source.write_text('#include "core.h"\n#include "big.h"\n#include "exactscalar.h"\nint main(){startq();for(int h=0;h<5;h++){for(auto [w,v]:q3[h].lo)cout<<h<<" "<<w<<" "<<v<<"\\n";}}\n')
    subprocess.run([sys.executable,str(OLD/'prepare.py')],cwd=work,check=True)
    subprocess.run(['g++','-O2','-std=c++17','-I',str(OLD),str(source),'-lgmpxx','-lgmp','-o',str(work/'lowest')],cwd=work,check=True)
    raw=subprocess.check_output([str(work/'lowest')],cwd=work,text=True)
    L=[{} for _ in range(5)]
    for s in raw.splitlines():
        h,w,v=map(int,s.split());L[h][tuple(i for i in N if w>>i&1)]=v
    assert all(L)
    old=json.loads((packet/'old-evaluation-receipt.json').read_text())
    raw=(packet/'qx'/'0000').read_bytes()
    assert sha256(raw).hexdigest()==old['inputs']['0000']['scalar_sha256']
    lines=raw.decode().splitlines()
    assert len(lines)-1==int(lines[0])
    S=[{} for _ in range(5)]
    for line in lines[1:]:
        key,*vs=line.split()
        key=int(key);h=key>>60;m=key&((1<<52)-1)
        S[h][tuple(i for i in N if m>>i&1)]=list(map(Q,vs))
    checked=0
    for h in range(5):
        t,v=next(iter(L[h].items()))
        # Each branch is a one-dimensional invariant pairing, so every
        # stored highest-coordinate row is the same multiple of this line.
        seed=S[h].get(t,[Q(0)]*4)
        scalar=[x/v for x in seed]
        for w in set(L[h])|set(S[h]):
            assert S[h].get(w,[Q(0)]*4)==[x*L[h].get(w,0) for x in scalar]
            checked+=4
    return L,checked

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--packet',type=Path,required=True)
    p.add_argument('--work',type=Path,required=True)
    a=p.parse_args()
    work=a.work.resolve();work.mkdir(parents=True,exist_ok=False)
    expected=json.loads((HERE/'prescribed-scalar-trace-receipt.json').read_text())
    L,oldchecks=old_lowest(work,a.packet.resolve())
    eig=[];casimirs=[]
    for h,line in enumerate(L):
        r=Counter()
        for t,v in line.items():
            for (i,j),u in merge(t).items():
                for s,w in split(i,j).items():add(r,s,v*u*w)
        t,v=next(iter(line.items()));e=Q(r[t],v)
        assert r=={t:v*e for t,v in line.items() if v*e}
        assert e.denominator==1
        eig.append(int(e))
        w=weight(t)
        casimirs.append(int(c.scalar_product(w,tuple(x-y for x,y in zip(w,c.rho2)))))
        assert all(weight(t)==w for t in line)
        for f in data['lowering']:
            test=Counter()
            for t,v in line.items():
                for i,b in enumerate(t):
                    for d,q in br[f][b].items():
                        u=list(t);u[i]=d;put(test,u,v*q)
            assert not test
    assert eig==[-108,-56,-36,-28,0] and casimirs==[0,26,36,40,54]
    low=[L[0][(3,27,28)],L[1][(17,18,30)],L[2][(0,11,12)]]
    assert list(map(str,low))==expected['literal_lowest_coefficients']

    cart=[(0,0),(0,1),(1,0),(1,1)]
    def fan(a,b,p,q):
        z=omega(a,b)
        return z.get((p,q),0)+z.get((q,p),0)
    # Every nonzero entry for these four output pairs has total weight zero.
    # Solve the complete weight-zero block of the full symmetric pair map.
    # Other weights have zero RHS by exact native weight conservation.
    slots=[(i,j) for i in N for j in range(i,52) if weight((i,j))==(0,0,0,0)]
    index={z:i for i,z in enumerate(slots)}
    rows=[]
    for x in slots:
        row=[Q(0)]*len(slots)
        for y,v in cas(*x).items():
            z=tuple(sorted(y));assert z in index
            row[index[z]]+=v
        row[index[x]]-=54
        rows.append(row)
    # w(C-54)=2 Omega_sym. With F2=2F, 2 Omega_sym=F2/2.
    rhs=[[Q(fan(*x,p,q),2) for p,q in cart] for x in slots]
    sol=solve(rows,rhs)
    for r,b in zip(rows,rhs):
        assert [sum(v*sol[j][k] for j,v in enumerate(r)) for k in range(4)]==b

    @lru_cache(None)
    def mu(t):
        z=[Q(0)]*4
        for y,v in merge(t).items():
            y=tuple(sorted(y))
            if y in index:
                z=[a+v*b for a,b in zip(z,sol[index[y]])]
        out=[a*42336 for a in z]
        assert all(v.denominator==1 for v in out)
        return tuple(map(int,out))

    ward=0
    for a,b in P:
        got=[0]*4
        for t,z in split(a,b).items():
            got=[x+z*y for x,y in zip(got,mu(t))]
        assert got==[42336*fan(a,b,p,q) for p,q in cart]
        ward+=4

    # Independent reverse route: start with the entire dual pair for every
    # literal matter pair. Advance its Casimir powers BEFORE the split.
    # Form the full scalar source, including every original colour.
    J={ab:{(i,j):v*w for i,v in dual[ab[0]] for j,w in dual[ab[1]]} for ab in P}
    result=[]
    for m in range(4):
        total=0;terms=0;route=[Counter() for _ in cart]
        for (a,b),dualpair in J.items():
            source=Counter()
            for (i,j),v in dualpair.items():
                for t,z in split(i,j).items():add(source,t,v*z)
            terms+=len(source)
            # Use signed deletion/reinsertion rather than replacing and sorting.
            for t,z in source.items():
                for k,(p,q) in enumerate(cart):
                    add(route[k],t,3*z*fan(a,b,p,q))
                    for i,d in enumerate(t):
                        rem=t[:i]+t[i+1:]
                        u,s=signed((b,)+rem)
                        if s:add(route[k],u,(-1)**i*s*z*fan(a,d,p,q))
        for k,row in enumerate(route):
            total+=sum((1 if k in (0,3) else -1)*v*mu(t)[3-k] for t,v in row.items())
        assert route[1]==route[2]
        record={'power':m,'source_terms':terms,'remaining_triple_terms':list(map(len,route)),'cartan_coefficient_numerator':str(total)}
        assert record==expected['invariant_sources'][m],record
        result.append(record)
        print('INDEPENDENT_NATIVE_TRACE',json.dumps(record),flush=True)
        if m<3:
            for ab,d in J.items():
                r=Counter()
                for ij,v in d.items():
                    for uv,w in cas(*ij).items():add(r,uv,v*w)
                J[ab]=dict(r)
    dims=[1,324,1274,1053]
    A=[[d*e*k**m for d,e,k in zip(dims,eig,casimirs)] for m in range(4)]
    vals=[r[0] for r in solve(A,[[int(r['cartan_coefficient_numerator'])] for r in result])]
    actual=[a*b for a,b in zip(low,vals)]
    assert list(map(str,actual))==expected['literal_prescribed_values_common_scale']
    assert -1033*actual[0]-127008*actual[1]+28665*actual[2]==0
    out={'scope':'independent native trace; actual compatibility zero up to common nonzero scale',
         'native_lowest_coefficients_checked':oldchecks,'symmetric_weight_zero_pair_dimension':len(slots),
         'particular_ward_checks':ward,'trace_matrix':A,'invariant_sources':result,
         'literal_prescribed_values_common_scale':list(map(str,actual)),
         'primitive_ratio':[3969,-14,81],'compatibility_zero':True,'score_credit':0}
    (work/'independent-prescribed-scalar-trace.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2),flush=True)

if __name__=='__main__':main()
