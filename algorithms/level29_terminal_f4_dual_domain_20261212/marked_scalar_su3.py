"""Complete marked-scalar ghost bracket ideals, SU3 level 29, target length 11.

Continuation of 7af3bd0ce3810c7074e84ac6e74540ddd63490be.
Main score 76; no new gate, no positive differential.

In the literal +1 and +2 sectors of CONTINUATION.md there are two
first ghosts of each dotted species and one plus differentiated scalar.
The earlier leading ideal on the ghost bidegree (2,2) has rank 636
in dimension 784, tensored with the marked scalar colour (dimension 8).
Add every bracket of a first plus ghost with the marked scalar and
every bracket of a first minus ghost with that scalar, with all remaining
ghost spectators. The first is the split of the third jet with two
plus slots and one flavour slot. Its other split, second plus ghost
times undifferentiated scalar, lies in the earlier pure-ghost block.
The second is the split of the third jet with one plus, one minus and
one flavour slot. Its other splits lie in the pure-ghost block and
the minus differentiated scalar sector of that flavour. Order both
minus differentiated scalar sectors before both plus sectors: the
minus sectors were already entirely spanned in the leading-term sense
by the same-plus bracket (three first plus ghosts). Their spill lies
in the earlier pure-ghost or matter blocks. All these are literal
classical boundaries of length-ten words. Divided-jet coefficients
on the indicated leading brackets are nonzero; an overall column
sign or nonzero normalization does not change its span. No claim
that the earlier spill terms vanish is made.

The full ghost-and-mark ambient factor is exterior^2(adj) tensor
exterior^2(adj) tensor adj, dimension 6272. The combined bracket
rank is exactly 5656, quotient dimension 616. All 73 output weight
blocks are retained. The scalar ideal still acts on disjoint
spectator factors, with spill in the earlier matter sector.
The complete scalar quotient characters of bidegrees (4,2) and
(5,1) were certified in next_su3.py. Tensoring them with the full
new ghost-and-mark quotient and extracting invariant multiplicities
gives 45 and 32, replacing 110 and 80. Exactness of invariants is
used only to count the quotient, not to construct any projector.

Together with the earlier pure-ghost residual 90 this proves
rank(Q0: length 10 -> 11) >= 16141-1665-90-45-32 = 14309,
and dim H_classical(length 11) <= 167 (previously 280).
The exact incoming rank and induced d2 remain unknown. Both parities,
all finite-colour identities, and all first corrections remain required.

Producer uses exact integer elimination and two modular replays.
Independent dense modular replay builds commutators by NumPy matrix
multiplication and uses exterior bit-crossing signs and ordered pairs.
Standalone producer and independent review executed on Dec 12/13;
the published version factors out the pinned helper arithmetic.
Run from this directory: python -B marked_scalar_su3.py.
"""
from collections import Counter,defaultdict
from itertools import product,combinations
from next_su3 import F,W,wt,rank_sparse,quotient,ck,mult
import numpy as np

I=range(8)
P=list(combinations(I,2))
def wedge(i,j):
    return tuple(sorted((i,j))), (1 if i<j else -1 if i>j else 0)

def make():
    rows=defaultdict(list);cols=defaultdict(list)
    for a,b,m in product(P,P,I):rows[wt(a+b+(m,))].append((a,b,m))
    def put(w,terms):
        c=Counter()
        for a,b,m,v in terms:
            if v:c[a,b,m]+=v
        c={k:v for k,v in c.items() if v}
        assert all(wt(a+b+(m,))==w for a,b,m in c)
        if c:cols[w].append(c)
    for k,b,m in product(I,P,I):
        put(wt((k,)+b+(m,)), [((i,j),b,m,v) for i,j,v in F[k] if i<j])
        put(wt((k,)+b+(m,)), [(b,(i,j),m,v) for i,j,v in F[k] if i<j])
    for k,a,b,m in product(I,I,I,I):
        terms=[]
        for i,j,v in F[k]:
            x,s=wedge(i,a);y,t=wedge(j,b);terms.append((x,y,m,s*t*v))
        put(wt((k,a,b,m)),terms)
    base={w:len(c) for w,c in cols.items()}
    for k,a,b in product(I,I,P):
        terms=[];other=[]
        for i,j,v in F[k]:
            x,s=wedge(i,a);terms.append((x,b,j,s*v));other.append((b,x,j,s*v))
        put(wt((k,a)+b),terms);put(wt((k,a)+b),other)
    return rows,cols,base

def independent(expect):
    E=[(i,j) for i in range(3) for j in range(3) if i!=j]; B=[]
    for i,j in E+[(0,0),(1,1)]:
        a=np.zeros((3,3),dtype=np.int64);a[i,j]=1
        if i==j:a[2,2]=-1
        B.append(a)
    weights=[tuple(int(i==k)-int(j==k) for k in range(3)) for i,j in E]+[(0,0,0)]*2
    f=np.zeros((8,8,8),dtype=np.int64)
    for i,j in product(I,repeat=2):
        a=B[i]@B[j]-B[j]@B[i]
        f[:,i,j]=[a[x,y] for x,y in E+[(0,0),(1,1)]]
    def bits(s,d):return [sum(1<<(8*s+i) for i in a) for a in combinations(I,d)]
    def mul(a,b):
        if a&b:return 0,0
        return a|b,(-1)**sum((b&((1<<i)-1)).bit_count() for i in range(16) if a>>i&1)
    def weight(a,m):return tuple(sum(weights[i%8][k] for i in range(16) if a>>i&1)+weights[m][k] for k in range(3))
    rows=defaultdict(list);cols=defaultdict(list)
    for a,b,m in product(bits(0,2),bits(1,2),I):rows[weight(a|b,m)].append((a|b,m))
    def put(k,s,t,a,m):
        c=Counter()
        for i,j in product(I,repeat=2):
            v=int(f[k,i,j])
            if not v:continue
            if t==2:
                z,sg=mul(1<<(8*s+i),a)
                if sg:c[z,j]+=sg*v
            else:
                z,sg=mul(1<<(8*s+i),1<<(8*t+j));z,sg2=mul(z,a)
                if sg*sg2:c[z,m]+=sg*sg2*v
        c={x:v for x,v in c.items() if v}
        if c:
            w=weight(*next(iter(c)));assert all(weight(*x)==w for x in c);cols[w].append(c)
    for k,m in product(I,repeat=2):
        for s in (0,1):
            for a in bits(1-s,2):put(k,s,s,a,m)
        for a,b in product(bits(0,1),bits(1,1)):put(k,0,1,a|b,m)
    for k,s in product(I,(0,1)):
        for a,b in product(bits(s,1),bits(1-s,2)):put(k,s,2,a|b,0)
    def dense(row,columns,p):
        idx={x:i for i,x in enumerate(row)};a=np.zeros((len(columns),len(row)),dtype=np.int64)
        for j,c in enumerate(columns):
            for x,v in c.items():a[j,idx[x]]=v%p
        r=0
        for j in range(a.shape[1]):
            nz=np.flatnonzero(a[r:,j])
            if not len(nz):continue
            k=r+int(nz[0]);a[[r,k]]=a[[k,r]];a[r]=a[r]*pow(int(a[r,j]),-1,p)%p
            a[r+1:]=(a[r+1:]-a[r+1:,j,None]*a[r])%p;r+=1
            if r==len(a):break
        return r
    for p in (1000003,1000033):
        actual={w:dense(row,cols[w],p) for w,row in rows.items()}
        assert all(v==expect.get(w,0) for w,v in actual.items())
        assert len(actual)==73 and sum(actual.values())==5656
        print('Independent dense rank',p,sum(actual.values()))

if __name__=='__main__':
    rows,cols,base=make()
    r={w:rank_sparse(c,0) for w,c in cols.items()}
    for p in (1000003,1000033):assert r=={w:rank_sparse(c,p) for w,c in cols.items()}
    assert sum(rank_sparse(c[:base[w]],1000003) for w,c in cols.items())==636*8
    h=Counter({w:len(c)-r.get(w,0) for w,c in rows.items()})
    assert min(h.values())>=0
    assert (sum(map(len,rows.values())),sum(r.values()),sum(h.values()))==(6272,5656,616)
    independent(r)
    residuals=[ck(mult(h,quotient(a,b))) for a,b in [(4,2),(5,1)]]
    assert residuals==[45,32]
    assert 16141-1665-90-sum(residuals)==14309
    print('Full incoming rank lower bound 14309; classical H upper bound 167')
