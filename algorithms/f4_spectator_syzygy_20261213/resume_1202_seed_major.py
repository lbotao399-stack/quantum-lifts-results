"""Correct the seed-major indexing of the 1202 homogeneous matter contraction.
Reuses the two authenticated archives; all 230 raw and 29 transfer coordinates
are preserved. Independent rational and integer modular elimination.
"""
import gzip, hashlib, json, sys, zipfile
from fractions import Fraction as F
from pathlib import Path
root=Path(sys.argv[1])
def load(i,name,sha):
    with zipfile.ZipFile(root/f'github-actions-artifact-{i}.zip') as z:
        b=z.read(name)
    assert hashlib.sha256(b).hexdigest()==sha
    return b
k=load(16887151104,'1202/kernel.txt','de9a210821f92d26817ec6c228890fea0d365a72947329301e8a12d3cf11b8ed')
f=load(16899282643,'matter-seeds.txt.gz','41bf757649cd7178b87d76e5ca33644ec924ffccfb538d0235564c2fd1fd58af')
ls=k.decode().splitlines(); assert ls.pop(0)=='230 29'
K=[list(map(int,l.split())) for l in ls]
assert len(K)==230 and all(len(r)==29 for r in K)
lines=iter(gzip.decompress(f).decode().splitlines())
for l in lines:
    if l.startswith('I 1 2 0 2 '):
        assert l=='I 1 2 0 2 230 29 1'; break
else: raise ValueError('missing type')
rows=[];wrong=[];mixed=[];offset=0
for t in range(53):
    s=next(lines).split();assert s[0]=='S'
    i,c,o,d,n,r=map(int,s[1:]);assert i==t and o==offset
    offset+=c*d
    if c>1 and d>1:mixed.append([t,c,d,o])
    for _ in range(n):assert next(lines).split()[0]=='C'
    for _ in range(r):
        s=next(lines).split();assert s[0]=='R'
        v=list(map(int,s[3:]));assert len(v)==d
        for j in range(c):
            # CompleteThirdCoupling::value uses seed*plan.type.copies.
            rows.append([sum(v[h]*K[o+h*c+j][k] for h in range(d)) for k in range(29)])
            # Retain the previous incorrect contraction as a negative control.
            wrong.append([sum(v[h]*K[o+j*d+h][k] for h in range(d)) for k in range(29)])
assert offset==230 and len(rows)==50 and sum(any(r) for r in rows)==48
def exact(A):
    P={}
    for a in A:
        r={j:F(v) for j,v in enumerate(a) if v}
        while r:
            j=min(r);v=r[j]
            if j not in P:
                P[j]={k:x/v for k,x in r.items()};break
            for k,x in P[j].items():
                w=r.get(k,0)-v*x
                if w:r[k]=w
                else:r.pop(k,None)
    free=[j for j in range(29) if j not in P]
    V=[]
    for j in free:
        v=[F(i==j) for i in range(29)]
        for k,r in sorted(P.items(),reverse=True):
            v[k]=-sum(x*v[l] for l,x in r.items() if l!=k)
        V.append(v)
    assert all(v[j]==(i==k) for i,v in enumerate(V) for k,j in enumerate(free))
    assert all(sum(x*y for x,y in zip(a,v))==0 for a in A for v in V)
    return P,free,V
def modular(A,p):
    a=[[x%p for x in r] for r in A];r=0
    for j in range(29):
        i=next((i for i in range(r,len(a)) if a[i][j]),None)
        if i is None:continue
        a[i],a[r]=a[r],a[i]
        v=pow(a[r][j],-1,p);a[r]=[x*v%p for x in a[r]]
        for i in range(r+1,len(a)):
            v=a[i][j];a[i]=[(x-v*y)%p for x,y in zip(a[i],a[r])]
        r+=1
    return r
P,free,V=exact(rows);Q,_,_=exact(wrong)
primes=[1000003,1000033,1000037,1048571]
ranks=[modular(rows,p) for p in primes];bad=[modular(wrong,p) for p in primes]
assert len(P)==20 and len(free)==9 and ranks==[20]*4
assert len(Q)==29 and bad==[29]*4
matrix='50 29\n'+'\n'.join(' '.join(map(str,r)) for r in rows)+'\n'
assert hashlib.sha256(matrix.encode()).hexdigest()=='aa04a3e4531255b3f0459e7a608fc432879779454d0a14c44192c463bbc57b0a'
receipt={'type':'1202','raw_coordinates':230,'scalar_coordinates':29,
 'literal_factor_rows':50,'nonzero_rows':48,'correct_rank':20,'kernel_dimension':9,
 'free_coordinates':free,'kernel_basis':[[str(x) for x in v] for v in V],
 'exact_residual_checks':450,'mixed_blocks':mixed,'primes':primes,
 'independent_modular_ranks':ranks,'withdrawn_copy_major_rank':29,
 'wrong_order_control_ranks':bad,'matrix_sha256':hashlib.sha256(matrix.encode()).hexdigest(),
 'scope':'Complete homogeneous matter restriction only; affine membership unresolved',
 'score_credit':0}
print(json.dumps(receipt,indent=2))
