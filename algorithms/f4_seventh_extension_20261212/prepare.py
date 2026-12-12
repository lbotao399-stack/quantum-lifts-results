"""Read the original F4 input, verify its metric and reconstruct both tables."""
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import prod
from fractions import Fraction as Q
from pathlib import Path
import base64, gzip, hashlib, json

def read_native():
    raw=base64.b64decode(Path(__file__).with_name('native.b64').read_bytes())
    assert hashlib.sha256(raw).hexdigest()=='2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b'
    return json.loads(gzip.decompress(raw))

# Extremal words follow the original first_page/colour.py.
def wedge(indices):
    mask = 0
    sign = 1
    for i in indices:
        if (mask >> i) & 1:
            return 0, 0
        if (mask >> (i+1)).bit_count() & 1:
            sign = -sign
        mask |= 1 << i
    return mask, sign

@cache
def items(mask):
    if not mask:
        return ()
    bit = mask & -mask
    return (bit.bit_length()-1,) + items(mask ^ bit)

class Colour:
    def __init__(self):
        self.data = read_native()
        self.br = [[{} for j in range(52)] for i in range(52)]
        for i,j,row in self.data['brackets']:
            self.br[i][j] = dict(row)
            self.br[j][i] = {k:-v for k,v in row}
        self.metric = {(i,j):int(v) for i,j,v in self.data['metric']}
        self.inverse = {(i,j):Q(v) for i,j,v in self.data['inverse']}
        for i,j in combinations_with_replacement(range(52),2):
            assert sum(self.metric.get((i,k),0)*self.inverse.get((k,j),0) for k in range(52)) == (i==j)
        self.weights = [tuple(self.br[h][i].get(i,0) for h in range(4)) for i in range(52)]
        roots = {w:i for i,w in enumerate(self.weights) if i>=4}
        self.opposite = {i:roots[tuple(-x for x in w)] for w,i in roots.items()}
        self.positive = [i for w,i in roots.items() if w>(0,0,0,0)]
        self.roots = [(i,self.opposite[i],self.inverse[i,self.opposite[i]]) for i in self.positive]
        self.rho2 = tuple(sum(self.weights[i][j] for i in self.positive) for j in range(4))
        self.high = {}
        self.low = {}
        self.low_sign = {}
        self.norm = {}
        for degree in (3,4,5):
            higher = {i:{k for e in self.data['raising'] for k in self.br[e][i]} for i in self.positive}
            ideals = []
            for u in combinations(sorted(self.positive),degree):
                support = set(u)
                if any(higher[i] - support for i in u) or any(self.br[i][j] for i,j in combinations(u,2)):
                    continue
                h = wedge(u)[0]
                labels = []
                for e,f in zip(self.data['raising'],self.data['lowering']):
                    coroot = self.br[e][f]
                    den = sum(x*self.weights[e][k] for k,x in coroot.items())
                    labels.append(Q(2*sum(x*self.weight(h)[k] for k,x in coroot.items()),den))
                ideals.append((tuple(labels),h))
            # The archive indexes its A5 seed tensors by (0,1,0,3) first.
            ordered = sorted(ideals,reverse=(degree==5))
            if degree==3:
                assert [lab for lab,h in ordered]==[(0,0,2,0)]
            if degree==4:
                assert [lab for lab,h in ordered]==[(0,0,2,1)]
            if degree==5:
                assert [lab for lab,h in ordered]==[(0,1,0,3),(0,0,3,0)]
            self.high[degree] = [h for lab,h in ordered]
            assert len(ideals) == {3:1,4:1,5:2}[degree]
            for j,h in enumerate(self.high[degree]):
                u = items(h)
                l = tuple(self.opposite[i] for i in u)
                self.low[degree,j], self.low_sign[degree,j] = wedge(l)
                self.norm[degree,j] = prod(self.metric[i,k] for i,k in zip(u,l))
                assert self.scalar_product(self.weight(h),tuple(a+b for a,b in zip(self.weight(h),self.rho2))) == 18*degree
    @cache
    def weight(self,mask):
        return tuple(sum(self.weights[i][j] for i in items(mask)) for j in range(4))

    @cache
    def scalar_product(self,u,v):
        return sum(x*y*self.inverse.get((i,j),0) for i,x in enumerate(u) for j,y in enumerate(v))


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))

def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))

def mul(x,t):
    return tuple(a*t for a in x)

def integer(x):
    assert int(x)==x
    return int(x)

def invert(rows):
    n=len(rows)
    a=[[Q(x) for x in row]+[Q(i==j) for j in range(n)] for i,row in enumerate(rows)]
    for i in range(n):
        j=next(k for k in range(i,n) if a[k][i])
        a[i],a[j]=a[j],a[i]
        a[i]=[x/a[i][i] for x in a[i]]
        for k in range(n):
            if k!=i:
                a[k]=[x-a[k][i]*y for x,y in zip(a[k],a[i])]
    return [row[n:] for row in a]

c=Colour()
def coords(weight):
    def pair(e,f):
        h=c.br[e][f]
        return integer(Q(2*sum(x*weight[k] for k,x in h.items()),
                         sum(x*c.weights[e][k] for k,x in h.items())))
    return tuple(pair(e,f) for e,f in zip(c.data['raising'],c.data['lowering']))

weights=[coords(x) for x in c.weights]
assert c.data['raising']==[27,51,10,24]
assert [items(c.low[q]) for q in ((4,0),(5,0),(5,1))]==[(11,12,18,42),(9,11,12,18,42),(11,12,17,18,42)]
assert coords(c.rho2)==(2,2,2,2)
assert len(c.positive)==24
assert all(i in c.positive for i in c.data['raising'])

def audit():
    rev,s=zip(*[(j,-int(v)) for j,v in c.data['longest_weyl']])
    N=range(52)
    B=lambda i,j:c.metric.get((i,j),0)
    for i in N:
        assert rev[rev[i]]==i and s[i]*s[rev[i]]==1
        for j in N:
            assert B(i,j)==B(j,i)==s[i]*s[j]*B(rev[i],rev[j])
            assert c.inverse.get((i,j),0)==c.inverse.get((j,i),0)
            if i>=4:
                assert (B(i,rev[j])*s[j]>0) if j==i else B(i,rev[j])==0
            assert {rev[k]:s[k]*x for k,x in c.br[i][j].items()}=={
                k:s[i]*s[j]*x for k,x in c.br[rev[j]][rev[i]].items()}
            for k in N:
                assert sum(x*B(h,k) for h,x in c.br[i][j].items())==sum(x*B(i,h) for h,x in c.br[j][k].items())
    # The four Cartan pivots certify positivity on the remaining block.
    a=[[Q(B(i,j)) for j in range(4)] for i in range(4)]
    for i in range(4):
        assert a[i][i]>0
        for j in range(i+1,4):
            a[j]=[x-a[j][i]/a[i][i]*y for x,y in zip(a[j],a[i])]
    for i,j,k in combinations(N,3):
        z=Counter()
        for x,y,t in ((i,j,k),(j,k,i),(k,i,j)):
            for b,v in c.br[x][y].items():
                for d,u in c.br[b][t].items():
                    z[d]+=v*u
        assert all(x==0 for x in z.values())
    for k in N:
        z=Counter()
        for (i,j),v in c.inverse.items():
            for b,u in c.br[j][k].items():
                for a,t in c.br[i][b].items():
                    z[a]+=v*u*t
        assert {i:x for i,x in z.items() if x}=={k:18}

def character():
    roots=[weights[i] for i in c.data['raising']]
    rho=(1,1,1,1)
    for v in weights:
        assert all(sub(v,mul(roots[k],v[k])) in weights for k in range(4))
    def decompose(V):
        z=Counter()
        for w,b in V.items():
            tmp=add(w,rho)
            while min(tmp)<0:
                k=tmp.index(min(tmp))
                tmp=sub(tmp,mul(roots[k],tmp[k]))
                b=-b
            if min(tmp)>0:
                z[sub(tmp,rho)]+=b
        assert all(v>=0 for v in z.values())
        return +z
    def product(X,Y):
        z=Counter()
        for x,a in X.items():
            for y,b in Y.items():
                z[add(x,y)]+=a*b
        return z
    ext=[Counter({(0,0,0,0):1})]+[Counter() for _ in range(4)]
    for w in weights:
        for i in range(4,0,-1):
            ext[i].update({add(a,w):b for a,b in ext[i-1].items()})
    s=product(ext[3],ext[3])
    s.subtract(product(ext[2],ext[4]))
    assert decompose(ext[2])==Counter([(1,0,0,0),(0,1,0,0)])
    assert decompose(ext[3])==Counter([(0,0,0,0),(0,0,0,2),(0,1,0,0),(2,0,0,0),(0,0,2,0)])
    sym=decompose(s)
    assert (len(sym),sum(sym.values()))==(53,202)
    return sym

def write():
    with open('colour.dat','w') as f:
        def out(*x):
            print(*x,file=f)
        for i in c.data['raising']+c.data['lowering']:
            out(i)
        for s in weights:
            out(*s)
        for i in range(52):
            for j in range(52):
                out(len(c.br[i][j]),*[a for k,v in c.br[i][j].items() for a in (k,v)])
                out(c.metric.get((i,j),0),integer(c.inverse.get((i,j),0)*2))
        for h in (c.low[4,0],c.low[5,0],c.low[5,1]):
            out(h,*coords(c.weight(h)))
        L=c.weight(c.low[4,0])
        for i,r in enumerate(c.weights):
            w=add(L,r)
            out(integer(90-c.scalar_product(w,sub(w,c.rho2))))
        for e in sorted(c.positive,key=lambda e:c.weights[e]):
            out(e,c.opposite[e])
    sym=character()
    basis=[coords(tuple(int(i==j) for i in range(4))) for j in range(4)]
    mat=invert(basis)
    with open('extra.dat','w') as f:
        print(*[integer(2*sum(a[i]*b[j]*c.inverse[i,j] for i in range(4) for j in range(4)))
                for a in mat for b in mat],file=f)
        for b,v in c.data['longest_weyl']:
            print(b,-int(v),file=f)
        print(len(sym),file=f)
        for x,b in sorted(sym.items()):
            print(*x,b,file=f)
    print("verified brackets, contravariant metric, exterior ideals, 53 scalar types, 202 copies")

if __name__=="__main__":
    audit()
    write()
