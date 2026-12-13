"""Additional full scalar ideal bound at SU3 level29 middle length 13.

See ADDITIONAL_MIDDLE_AND_F4_ORBIT.md for the proof that the minors
certify additional independent invariant boundaries modulo the previous
disjoint ideals. These are rank lower bounds, not the full lift decision.
No native cochain projection or homogeneous correction selection.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from functools import cache
from math import prod
from random import Random
import numpy as np
import sympy as s
# All middle ghost bracket ranks in literal colour weights.
E=[(i,j) for i in range(3) for j in range(3) if i!=j]
W=[tuple(int(k==i)-int(k==j) for k in range(3)) for i,j in E]+[(0,0,0)]*2
B=[]
for i,j in E+[(0,0),(1,1)]:
    m=s.zeros(3);m[i,j]=1
    if i==j:m[2,2]=-1
    B.append(m)
F=[[] for _ in B]
for i,j in product(range(8),repeat=2):
    m=B[i]*B[j]-B[j]*B[i]
    for k,(a,b) in enumerate(E+[(0,0),(1,1)]):
        if m[a,b]:F[k].append((i,j,int(m[a,b])))
def wt(*a):return tuple(sum(W[i][k] for i in a) for k in range(3))
P=list(combinations(range(8),2));rows=defaultdict(list);cols=defaultdict(list)
for (i,j),k in product(P,range(8)):rows[wt(i,j,k)].append((i,j,k))
for k,b in product(range(8),repeat=2):
    cols[wt(k,b)].append({(i,j,b):v for i,j,v in F[k] if i<j})
for k,a in product(range(8),repeat=2):
    c=Counter()
    for i,j,v in F[k]:
        if i!=a:c[min(i,a),max(i,a),j]+=v*(1 if i<a else -1)
    cols[wt(k,a)].append(c)
H=Counter()
for w,row in rows.items():
    idx={a:i for i,a in enumerate(row)};m=s.zeros(len(row),len(cols[w]))
    for j,c in enumerate(cols[w]):
        for a,v in c.items():m[idx[a],j]=v
    H[w]=len(row)-m.rank()
assert sum(H.values())==105
rho=(1,0,-1)
def multiplicity(ch,w):
    return sum((-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))*ch[tuple(w[i]+rho[i]-rho[p[i]] for i in range(3))] for p in permutations(range(3)))
assert {w:multiplicity(H,w) for w in H if w[0]>=w[1]>=w[2] and multiplicity(H,w)}=={(3,-1,-2):1,(1,0,-1):1,(2,0,-2):1,(2,1,-3):1}
# Complete finite list of cyclic trace words for the chosen witness family.
G=[]
for j in range(2,10):
    for n in range(max(0,j-3),min(6,j)+1):
        for inds in combinations(range(j),n):
            w=tuple(0 if i in inds else 1 for i in range(j))
            if w==min(w[k:]+w[:k] for k in range(j)):G.append((w,n,j-n))
@cache
def traces(a,b,start=0):
    if a==b==0:return ((),)
    out=[]
    for i,(w,c,d) in enumerate(G[start:],start):
        if c<=a and d<=b:out.extend((i,)+t for t in traces(a-c,b-d,i))
    return tuple(out)
# Covariant words with at most four factors. 2 denotes [X,Y].
def degree(w):return (w.count(0)+w.count(2),w.count(1)+w.count(2))
V=[w for n in range(1,5) for w in product(range(3),repeat=n) if w.count(2)<=1 and degree(w)[0]<=7 and degree(w)[1]<=3]
# Seeds: each has exactly one commutator factor, hence belongs to the ideal.
# Highest offdiagonal entries and highest 2x2 determinants of two covariants.
seeds=defaultdict(list)
def add(label,terms):
    fs=terms[0][1];a=sum(degree(V[i])[0] for i,r,c in fs);b=sum(degree(V[i])[1] for i,r,c in fs)
    if a>7 or b>3 or sum(V[i].count(2) for i,r,c in fs)!=1:return
    ts=traces(7-a,3-b)
    seeds[label].extend((terms,t) for t in ts)
for i in range(len(V)):add('8',((1,((i,2,0),)),))
for i,j in combinations(range(len(V)),2):add('27',((1,((i,2,0),(j,2,0))),))
for i,j in combinations(range(len(V)),2):
    for k in range(len(V)):
        if sum(V[l].count(2) for l in (i,j,k))!=1:continue
        if sum(degree(V[l])[0] for l in (i,j,k))>7 or sum(degree(V[l])[1] for l in (i,j,k))>3:continue
        for label,r,c in [('35',1,0),('35bar',2,1)]:
            add(label,((1,((i,2,0),(j,r,c),(k,2,0))),(-1,((j,2,0),(i,r,c),(k,2,0)))))
assert {k:len(v) for k,v in seeds.items()}=={'8':226,'27':755,'35':3103,'35bar':3103}
rng=Random(71829)
def matgen():
    vals=[rng.randrange(-5,6) for _ in range(8)];m=np.array(vals+[0],dtype=object).reshape(3,3);m[2,2]=-m[0,0]-m[1,1];return m
def evalnumpy(x,y):
    ms=[x,y,x@y-y@x]
    def word(w):
        m=np.eye(3,dtype=object)
        for i in w:m=m@ms[i]
        return m
    tv=[sum(m[i,i] for i in range(3)) for w,_,_ in G for m in [word(w)]]
    mats=[word(w) for w in V]
    return {k:[sum(sg*prod(mats[i][r,c] for i,r,c in fs) for sg,fs in terms)*prod(tv[i] for i in t) for terms,t in cs] for k,cs in seeds.items()}
def rankmod(a,p):
    a=np.array([[int(v)%p for v in row] for row in a],dtype=np.int64);r=0;cs=[];rs=list(range(len(a)))
    for j in range(a.shape[1]):
        z=np.flatnonzero(a[r:,j])
        if not len(z):continue
        i=r+int(z[0]);a[[r,i]]=a[[i,r]];rs[r],rs[i]=rs[i],rs[r]
        a[r]=a[r]*pow(int(a[r,j]),-1,p)%p;a[r+1:]=(a[r+1:]-a[r+1:,j,None]*a[r])%p
        r+=1;cs.append(j)
        if r==len(a):break
    return r,rs[:r],cs
A={k:[] for k in seeds};samples=[]
for _ in range(220):
    x,y=matgen(),matgen();samples.append((x,y));v=evalnumpy(x,y)
    for k in A:A[k].append(v[k])
# Independent SymPy exact matrix product on the selected rows and columns;
# exact integer minor determinant residue certifies rational independence.
def evalsym(x,y,columns):
    x=s.Matrix(x.tolist());y=s.Matrix(y.tolist());ms=[x,y,x*y-y*x]
    @cache
    def word(w):
        m=s.eye(3)
        for i in w:m=m*ms[i]
        return m
    return [sum(sg*prod(word(V[i])[r,c] for i,r,c in fs) for sg,fs in terms)*prod(word(G[i][0]).trace() for i in t) for terms,t in columns]
expected={'8':(58,133934,557427),'27':(127,718496,578719),'35':(116,224207,733750),'35bar':(116,378767,203558)}
total=0
for k,a in A.items():
    r,rs,cs=rankmod(a,1000003);r2=rankmod(a,1000033)[0]
    assert r==r2
    minor=[[a[i][j] for j in cs] for i in rs]
    assert minor==[evalsym(*samples[i],[seeds[k][j] for j in cs]) for i in rs]
    from sympy.polys.matrices import DomainMatrix
    d=int(DomainMatrix.from_Matrix(s.Matrix(minor)).det());assert d%1000003
    assert (r,d%1000003,d%1000033)==expected[k]
    total+=r
    print(k,r,r2,d%1000003,d%1000033,flush=True)
assert total==417 and 938-total==521 and 5180+total==5597
print('Middle terminal classical incoming rank >=5597, H <=521')
