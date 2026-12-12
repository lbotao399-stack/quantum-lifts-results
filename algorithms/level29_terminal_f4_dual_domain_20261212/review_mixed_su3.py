"""Independent literal exterior-bitmask modular check; dense elimination by torus weight."""
from itertools import combinations,product
from collections import defaultdict,Counter
import numpy as np
B=[];weights=[]
for i,j in product(range(3),repeat=2):
    if i!=j:
        x=np.zeros((3,3),dtype=np.int64);x[i,j]=1;B.append(x);weights.append(tuple(int(k==i)-int(k==j) for k in range(3)))
for i in (0,1):
    x=np.zeros((3,3),dtype=np.int64);x[i,i]=1;x[2,2]=-1;B.append(x);weights.append((0,0,0))
F=defaultdict(list)
for i,j in product(range(8),repeat=2):
    x=B[i]@B[j]-B[j]@B[i]
    for k,v in enumerate([x[a,b] for a,b in product(range(3),repeat=2) if a!=b]+[x[0,0],x[1,1]]):
        if v:F[k].append((i,j,int(v)))
def bits(x):return [i for i in range(24) if x>>i&1]
def w(x):return tuple(sum(weights[i%8][j] for i in bits(x)) for j in range(3))
def wedge(x,y):
    if x&y:return 0,0
    return x|y,(-1)**sum(a>b for a in bits(x) for b in bits(y))
def mon(s,n):return [sum(1<<(8*s+i) for i in t) for t in combinations(range(8),n)]
def bracket(k,a,b):
    z=Counter()
    for i,j,v in F[k]:
        if a==b and i>=j:continue
        y,s=wedge(1<<(8*a+i),1<<(8*b+j))
        if s:z[y]+=s*v
    return z
def mul(z,x):
    c=Counter()
    for y,v in z.items():
        t,s=wedge(y,x)
        if s:c[t]+=s*v
    return c
def rank(rows,cols,p):
    ind={m:i for i,m in enumerate(rows)}
    A=np.zeros((len(rows),len(cols)),dtype=np.int64)
    for j,c in enumerate(cols):
        for m,v in c.items():
            if v:A[ind[m],j]=v%p
    r=0
    for j in range(A.shape[1]):
        candidates=np.flatnonzero(A[r:,j])
        if not len(candidates):continue
        i=r+int(candidates[0]);A[[r,i]]=A[[i,r]]
        A[r,j:]=A[r,j:]*pow(int(A[r,j]),-1,p)%p
        A[r+1:,j:]=(A[r+1:,j:]-A[r+1:,j:j+1]*A[r,j:])%p
        r+=1
        if r==len(rows):break
    return r
def check(marked):
    rows=defaultdict(list);cols=defaultdict(list)
    def put(c):
        c={m:v for m,v in c.items() if v}
        if c:
            ws={w(m) for m in c};assert len(ws)==1;cols[ws.pop()].append(c)
    if not marked:
        for a,b in product(mon(0,2),mon(1,2)):rows[w(a|b)].append(a|b)
        for k,b in product(range(8),mon(1,2)):put(mul(bracket(k,0,0),b))
        for k,a in product(range(8),mon(0,2)):put(mul(bracket(k,1,1),a))
        for k,a,b in product(range(8),mon(0,1),mon(1,1)):put(mul(bracket(k,0,1),a|b))
    else:
        for a,b,c in product(mon(0,2),mon(1,1),mon(2,1)):rows[w(a|b|c)].append(a|b|c)
        for k,b,c in product(range(8),mon(1,1),mon(2,1)):put(mul(bracket(k,0,0),b|c))
        for t,a in product(mon(2,2),mon(0,1)):
            # Literal odd derivation: first plus spectator is closed. Split each marked jet in turn.
            src=a|t;seq=bits(src);col=Counter()
            for j,k in enumerate(seq):
                if k<16:continue
                left=sum(1<<i for i in seq[:j]);right=sum(1<<i for i in seq[j+1:])
                for y,v in bracket(k-16,0,1).items():
                    z,s=wedge(left,y);z,q=wedge(z,right)
                    if s*q:col[z]+=(-1)**j*s*q*v
            put(col)
    expected=735 if marked else 636
    result=[]
    for p in (1000003,1000033):result.append({wt:rank(r,cols.get(wt,[]),p) for wt,r in rows.items()})
    assert result[0]==result[1] and sum(result[0].values())==expected
    print('marked' if marked else 'unmarked',sum(map(len,rows.values())),expected,'two independent dense modular replays')
if __name__=='__main__':check(False);check(True)
