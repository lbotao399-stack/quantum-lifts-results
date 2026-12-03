"""Independent offline character, signed trace and Cartan audit. NumPy only."""
import argparse, json, math, pathlib, collections
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
import numpy as np

def odd(L): return (1+len(L[2]))%2
def sg(n): return (-1)**(n%2)
def decode(m): return tuple(tuple((a,b,tuple(S)) for a,b,S in w) for w in m)

@lru_cache(None)
def ct(w):
    if len(w)%2:return ()
    f=[L for L in w if odd(L)]
    if len(set(f))<len(f):return ()
    c=2*sg(sum(x>y for i,x in enumerate(f) for y in f[i+1:]))
    return tuple((tuple(sorted((j,L) for L in w)),c) for j in range(3))

def cm(a,b):
    d=defaultdict(int)
    for x,c in a.items():
        f=[i for i in x if odd(i[1])]
        for y,e in b:
            g=[j for j in y if odd(j[1])]
            if set(f)&set(g):continue
            d[tuple(sorted(x+y))]+=c*e*sg(sum(i>j for i in f for j in g))
    return {k:v for k,v in d.items() if v}

def cartan(expr):
    d=defaultdict(int)
    for m,c in expr:
        a={():c}
        for w in m:
            a=cm(a,ct(w))
            if not a:break
        for k,v in a.items():d[k]+=v
    return {k:v for k,v in d.items() if v}

def rank(rows,p=1000003):
    piv={}
    for a in rows:
        q={k:v%p for k,v in a.items() if v%p}
        while q:
            k=min(q);v=q[k]
            if k not in piv:
                inv=pow(v,-1,p)
                piv[k]={x:y*inv%p for x,y in q.items()};break
            for x,y in piv[k].items():
                z=(q.get(x,0)-v*y)%p
                if z:q[x]=z
                elif x in q:del q[x]
    return len(piv)

@lru_cache(maxsize=80000)
def trcanon(w):
    if len(w)==1:return 0,None
    f=sum(map(odd,w));d={}
    for v,s in [(w,1),(w[::-1],sg(len(w)+f*(f-1)//2))]:
        for i in range(len(w)):
            a=sum(map(odd,v[:i]));k=v[i:]+v[:i];c=s*sg(a*(f-a))
            if k in d and d[k]!=c:return 0,None
            d[k]=c
    k=min(d);return d[k],k

def mcanon(m):
    c=1;ls=[]
    for w in m:
        s,v=trcanon(w)
        if not s:return 0,None
        c*=s;ls.append(v)
    f=[w for w in ls if sum(map(odd,w))%2]
    if len(set(f))<len(f):return 0,None
    return c*sg(sum(x>y for i,x in enumerate(f) for y in f[i+1:])),tuple(sorted(ls))

@lru_cache(None)
def split(L):
    a,b,S=L;out=[]
    for x,y in product(range(a+1),range(b+1)):
        for n in range(len(S)+1):
            for U in combinations(S,n):
                V=tuple(i for i in S if i not in U);A=(x,y,U);B=(a-x,b-y,V)
                if x+y+len(U) and a-x+b-y+len(V):
                    out.append((sg(len(S)+odd(A)*len(V)+sum(i>j for i in U for j in V)),(A,B)))
    return tuple(out)

@lru_cache(maxsize=30000)
def imgword(m,op):
    d=defaultdict(int);before=0
    for i,w in enumerate(m):
        for j,L in enumerate(w):
            a,b,S=L
            if op==0:rr=[(sg(before)*c,v) for c,v in split(L)]
            elif op==3:rr=[(a+1,((a+1,b-1,S),))] if b else []
            else:rr=[(1,((a,b,tuple(sorted(op-1 if u==op else u for u in S))),))] if op in S and op-1 not in S else []
            for c,v in rr:
                s,k=mcanon(m[:i]+(w[:j]+v+w[j+1:],)+m[i+1:])
                if s:d[k]+=s*c
            before+=odd(L)
    return tuple((k,c) for k,c in d.items() if c)

def img(expr,op):
    d=defaultdict(int)
    for m,c in expr:
        for k,v in imgword(m,op):d[k]+=c*v
    return {k:v for k,v in d.items() if v}

def weight(m):
    return tuple(sum((a,b,*(int(i in S) for i in range(3)))[k] for w in m for a,b,S in w) for k in range(5))

@lru_cache(None)
def prof(mu,Y):
    if min(mu)<0 or sum(mu)<Y:return Counter(),0
    D=sum(mu)-Y
    low=[tuple(int(i==j) for i in range(5)) for j in range(5)]
    hi=[]
    for a,b in product(range(mu[0]+1),range(mu[1]+1)):
        for k in range(4):
            for S in combinations(range(3),k):
                w=(a,b,*(int(i in S) for i in range(3)))
                if 2<=sum(w)<=D+1 and all(x<=m for x,m in zip(w,mu)):hi.append(w)
    out=Counter();bound=0
    def rec(rem,d,start,ls):
        nonlocal bound
        if not d:
            counts=Counter(ls);counts.update({w:n for w,n in zip(low,rem) if n})
            if sum(counts.values())!=Y:return
            bo=tuple(sorted(n for w,n in counts.items() if sum(w[2:])%2))
            fe=tuple(sorted(n for w,n in counts.items() if not sum(w[2:])%2))
            out[bo,fe]+=1
            bound+=math.factorial(Y)//math.prod(math.factorial(n) for n in counts.values())*2**(Y-1)
            return
        for i in range(start,len(hi)):
            w=hi[i];cost=sum(w)-1
            if cost<=d and all(a>=b for a,b in zip(rem,w)):
                rec(tuple(a-b for a,b in zip(rem,w)),d-cost,i,ls+[w])
    rec(mu,D,0,[])
    return out,bound

def hwprof(s,Y):
    mu=(s,s,6-s,3-s,3-s);rho=(2,1,0);res=Counter()
    for pi in permutations(range(3)):
        k=sg(sum(pi[i]>pi[j] for i in range(3) for j in range(i+1,3)))
        w=tuple(mu[i+2]+rho[i]-rho[pi[i]] for i in range(3))
        for sp,f in [(mu[:2],k),((s+1,s-1),-k)]:
            for v,c in prof(sp+w,Y)[0].items():res[v]+=c*f
    return {k:v for k,v in res.items() if v},prof(mu,Y)[1]

def haar(G,p,g,req):
    roots=[]
    for i,j in combinations(range(3),2):
        for x,y in product([-1,1],repeat=2):
            roots.append(tuple(x if k==i else y if k==j else 0 for k in range(3)))
    for i in range(3):
        for x in [-1,1]:
            roots.append(tuple(x*(1 if G=='SO' else 2) if k==i else 0 for k in range(3)))
    m=max(y for s,y in req)
    B=m*max(abs(x) for r in roots for x in r)+max(sum(max(0,r[i]) for r in roots) for i in range(3))
    M=2**B.bit_length();w=pow(g,(p-1)//M,p)
    assert pow(w,M//2,p)!=1 and pow(w,M,p)==1
    pts=np.array(list(product(range(M),repeat=3)),dtype=np.int64)
    powers=np.array([pow(w,i,p) for i in range(M)],dtype=np.int64)
    vals=powers[(pts@np.array(roots).T)%M].T
    V=np.ones(len(pts),dtype=np.int64)
    h=np.zeros((m+1,len(pts)),dtype=np.int64);e=h.copy();h[0]=1;e[0]=1
    for z in vals:V=V*(1-z)%p
    for z in list(vals)+[np.ones(len(pts),dtype=np.int64)]*3:
        for n in range(1,m+1):h[n]=(h[n]+z*h[n-1])%p
        for n in range(m,0,-1):e[n]=(e[n]+z*e[n-1])%p
    cache={};ans={}
    for s,Y in req:
        profiles,U=hwprof(s,Y);tot=0
        for (bo,fe),c in profiles.items():
            if (bo,fe) not in cache:
                A=V.copy()
                for n in bo:A=A*h[n]%p
                for n in fe:A=A*e[n]%p
                cache[bo,fe]=int(A.sum()%p)*pow(48*M**3,-1,p)%p
            tot+=c*cache[bo,fe]
        ans[s,Y]=(tot%p,U)
    return ans,M,B

def main():
    parser=argparse.ArgumentParser(description="Offline SO(7)/USp(6) j=24 audit")
    parser.add_argument("root",type=pathlib.Path,nargs="?",help="Extracted original packet root")
    parser.add_argument("--out",type=pathlib.Path,default=pathlib.Path("independent_audit.json"))
    args=parser.parse_args()
    req=[(s,Y) for s,L in [(0,10),(1,9),(2,8),(3,7)] for Y in [L-1,L,L+1]]+[(0,8),(0,12)]
    dims={};p,q=998244353,2013265921
    for G in ["SO","Sp"]:
        a,M,B=haar(G,p,3,req);b,_,_=haar(G,q,31,req);rr=[]
        for (s,Y),(v,U) in sorted(a.items()):
            vv=b[s,Y][0];dim=v+p*((vv-v)*pow(p,-1,q)%q)
            assert dim<=U<min(p,q)
            rr.append({"s":s,"L":Y,"dimension":dim,"word_bound":U,"residues":[v,vv]})
        dims[G]={"grid":M,"exponent_bound":B,"rows":rr}
    expected={"SO":[929,1863,1837,772,107,7146,7306,3622,4216,4683,2418,386,476,250],
              "Sp":[929,1861,1832,770,107,7142,7294,3610,4216,4678,2412,386,476,249]}
    for G in dims:assert [x["dimension"] for x in dims[G]["rows"]]==expected[G]
    report={"character_dimensions":dims,"full_finite_colour_ranks_replayed":False}
    if args.root:
        root=args.root;result={}
        for name,n,cr,s,L in [
             ("reversal_Sp_r0_Y10_seed3",20,20,0,10),
             ("reversal_Sp_r2_Y8_seed2",129,129,2,8),
             ("reversal_SO_odd_r3_Y8_seed3",7,6,3,8)]:
            data=json.loads((root/"usp"/(name+"_certificates.json")).read_text())
            exprs=[[(decode(t["traces"]),t["coefficient"]) for t in a["terms"]] for a in data["operators"]]
            for expr in exprs:
                assert all(weight(m)==(s,s,6-s,3-s,3-s) and sum(map(len,m))==L for m,c in expr)
                for op in range(4):assert not img(expr,op)
            rk=rank([cartan(e) for e in exprs]);assert len(exprs)==n and rk==cr
            result[name]={"operators":n,"terms":sum(map(len,exprs)),"Cartan_rank_mod_1000003":rk,"exact_Q0_and_HW":True}
        raw=json.loads((root/"so7"/"monotone_representative_integer.json").read_text())["terms"]
        letters=[(0,0,(i,)) for i in range(3)]+[(0,0,tuple(k for k in range(3) if k!=i)) for i in range(3)]+[(0,0,(0,1,2))]
        coeff=[1,1,1,1,-1,1,-1]
        expr=[(tuple(tuple(letters[i] for i in w) for w in m),c*math.prod(coeff[i] for w in m for i in w)) for m,c in raw]
        assert all(not img(expr,op) for op in range(4)) and not cartan(expr)
        report["integer_polynomials"]=result
        report["SO_BMN_integer"]={"terms":len(raw),"exact_Q0_HW_and_Cartan_zero":True,"BMN_to_Taylor_signs":coeff}
    args.out.write_text(json.dumps(report,indent=2)+"\n")
    print("PASS: 28 character dimensions;", "156 integer representatives and one SO BMN polynomial" if args.root else "character-only replay")

if __name__=="__main__":main()
