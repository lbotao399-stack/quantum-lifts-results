"""Complete finite-colour Schur product calculation with exact traceless Wick forms."""
from collections import Counter
from functools import cache
from itertools import product, permutations
import json
from pathlib import Path
import numpy as np
import sympy as sy

HERE=Path(__file__).resolve().parent

def odd(word):
    return word.count("L") % 2

@cache
def canonical(words):
    out=[]
    sign=1
    for w in words:
        if not w:
            sign*=4
            continue
        pairs=[(w[j:]+w[:j],(-1)**(odd(w[:j])*odd(w[j:]))) for j in range(len(w))]
        z,s=min(pairs)
        if (z,-s) in pairs or (odd(z) and z in out): return (),0
        sign*=s*(-1)**sum(odd(v)*odd(z) for v in out if v>z)
        out.append(z)
    return tuple(sorted(out)),sign

@cache
def words(a,n,minlen,start=""):
    if a==n==0: return [()]
    pool=[]
    for k in range(minlen,a+n+1):
        for letters in product("LX",repeat=k):
            z="".join(letters)
            if z<start or z.count("L")>a or z.count("X")>n:continue
            if canonical((z,))!=((z,),1): continue
            for tail in words(a-z.count("L"),n-z.count("X"),minlen,z):
                if odd(z) and z in tail:continue
                pool.append((z,)+tail)
    return sorted(pool)

def boundaries(a,n):
    # The unique letter of Taylor degree two is put first by cyclicity.
    rows={}
    for da,dn,label,replacements in [(1,1,"DX",(("LX",1),("XL",-1))),(2,0,"DL",(("LL",1),))]:
        for aa in range(a-da+1):
            for nn in range(n-dn+1):
                if aa+nn==0:continue
                for v in product("LX",repeat=aa+nn):
                    if v.count("L")!=aa:continue
                    for rest in words(a-da-aa,n-dn-nn,2):
                        row=Counter()
                        for repl,c in replacements:
                            w,s=canonical((repl+"".join(v),)+rest)
                            if s:row[w]+=s*c
                        rows[(label,"".join(v),*rest)]={w:c for w,c in row.items() if c}
    return rows

def project(w):
    # Replace all matrices in the ket with their traceless parts.
    flat="".join(w)
    out=Counter()
    for mask in range(1<<len(flat)):
        split=[]; keep=[]; i=0; s=1
        for trace in w:
            rem=""
            for letter in trace:
                if mask>>i&1:
                    split.append(letter)
                else:
                    if letter=="L":s*=(-1)**split.count("L")
                    rem+=letter
                i+=1
            keep.append(rem)
        v,t=canonical(tuple(keep+split))
        if t:out[v]+=s*t*(-1)**len(split)*4**(len(flat)-len(split))
    return {v:t for v,t in out.items() if t}

def slot_cycles(w):
    # Ordered L slots precede X slots, with the trace order within each species.
    flat="".join(w)
    seq=sorted(range(len(flat)),key=flat.__getitem__)
    perm=[]
    for t in w:
        j=len(perm)
        perm+=list(range(j+1,j+len(t)))+[j]
    return [seq.index(perm[i]) for i in seq]

def wick(a,n,basis):
    # Covariance insertion is idempotent, so one projected side suffices.
    if a+n==0:return sy.eye(1)
    proj=[project(w) for w in basis]
    allu=sorted(set().union(*(set(p) for p in proj)))
    signs=[]; maps=[]
    for pi in permutations(range(a)):
        phase=(-1)**sum(i>j for k,i in enumerate(pi) for j in pi[k+1:])
        for sigma in permutations(range(a,a+n)):
            maps.append(pi+sigma);signs.append(phase)
    phi=np.array(maps,dtype=np.int16)
    mu=np.argsort(phi,axis=1)
    phase=np.array(signs,dtype=np.int64)
    I=np.arange(a+n,dtype=np.int16)[None,:]
    row=np.arange(len(phi))[:,None]
    # The number of independent colour labels is the number of cycles of
    # left^{-1} * phi^{-1} * right * phi.
    left=np.argsort(np.array([slot_cycles(w) for w in basis]),axis=1)
    contractions=[]
    for v in allu:
        r=np.array(slot_cycles(v))[phi]
        conj=mu[row,r]
        def inner(inv):
            p=inv[conj]
            m=np.minimum(p,I)
            for _ in range((a+n-1).bit_length()):
                m=np.minimum(m,m[row,p])
                p=p[row,p]
            return int(phase @ (4**np.sum(m==I,axis=1)))
        contractions.append([inner(inv) for inv in left])
    W=sy.Matrix(contractions)
    G=sy.Matrix([[proj[j].get(v,0) for v in allu] for j in range(len(basis))])*W/4**(a+n)
    assert G==G.T
    return G

def asrows(M):return [[str(t) for t in row] for row in M.tolist()]

def spectrum(a,n):
    for i,j,k in product(range(4),range(3),range(2)):
        for bits in product(range(2),repeat=3):
            if sum(bits)!=a or 2*i+3*j+4*k+sum((h+1)*b for h,b in enumerate(bits))!=n:continue
            yield "2"*i+"3"*j+"4"*k+"".join("ABC"[h] for h,b in enumerate(bits) if b)

def unpack(label):
    return canonical(tuple("X"*int(k) if k.isdigit() else "L"+"X"*("ABC".index(k)+1) for k in label))

def multiply(u,v):
    if set(u)&set(v)&set("ABC"):return 0,""
    s=(-1)**sum(x>y for x in u for y in v if min(x,y)>="A")
    return s,"".join(sorted(u+v))

def solve(a,n):
    traces=words(a,n,2)
    if not traces:G=sy.zeros(0)
    else:G=wick(a,n,traces)
    src=boundaries(a,n)
    D=sy.zeros(len(traces),len(src))
    for j,col in enumerate(src.values()):
        for w,c in col.items(): D[traces.index(w),j]=c
    labs=sorted(spectrum(a,n))
    P=sy.zeros(len(traces),len(labs))
    for j,label in enumerate(labs):
        w,s=unpack(label)
        P[traces.index(w),j]=s
    _,piv=(G*D).to_DM().rref()
    B=D[:,list(piv)]
    H=P-B*(B.T*G*B).inv(method="DM")*B.T*G*P
    assert (D.T*G*H).is_zero_matrix
    assert G.to_DM().rank()==len(piv)+len(labs)==G.row_join(G*H).to_DM().rank()
    assert (H.T*G*H).det()>0
    out=dict(a=a,n=n,traces=traces,raw_gram=asrows(G),
             sources=[list(s) for s in src],boundary=[{traces.index(t):c for t,c in v.items()} for v in src.values()],
             rank=G.to_DM().rank(),independent_boundaries=piv,
             labels=labs,harmonic=asrows(H),gram=asrows(H.T*G*H),loss=asrows(P.T*G*P-H.T*G*H))
    print(a,n,len(traces),len(src),G.to_DM().rank(),len(piv),labs,out['gram'],out['loss'],flush=True)
    return out

def main():
    sectors=[solve(a,n) for a in range(4) for n in range(7)]
    charge={lab:(s['a'],s['n']) for s in sectors for lab in s['labels']}
    table=[]; triples=[]
    for u,v in product(charge,repeat=2):
        a,n=[sum(q) for q in zip(charge[u],charge[v])]
        if a>3 or n>6: continue
        sig,w=multiply(u,v)
        assert sig==0 or charge[w]==(a,n)
        table.append([u,v,sig,w])
        for z,(az,nz) in charge.items():
            if a+az>3 or n+nz>6: continue
            sl,l=multiply(w,z)
            st,t=multiply(v,z); sr,r=multiply(u,t)
            assert sl*sig==st*sr and (sl*sig==0 or r==l)
            triples.append([u,v,z,sl*sig,l if sl*sig else ""])
    print("basis,ordered products,associativity",len(charge),len(table),len(triples))
    for name,obj in [('sectors',sectors),('products',table),('associativity',triples)]:
        (HERE/(name+'.json')).write_text(json.dumps(obj,sort_keys=True,separators=(',',':'))+'\n')

if __name__=="__main__": main()
