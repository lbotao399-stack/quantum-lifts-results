"""Exact SO(19) one-excess d4 witness and all earlier images.
No archived ranks, finite fields, or external numerical libraries.
Each monomial is represented by its exponents in x,y,z,U,V order.
"""
from fractions import Fraction as F
from math import factorial,prod,comb
from pathlib import Path
import json
from collections import defaultdict,Counter
from itertools import combinations,combinations_with_replacement,chain
from functools import lru_cache
def words(m,g):
 for a in range(m-g+1):
  for c in range(m-g-a+1):
   b=m-g-a-c
   for u in range(max(g-1,0),min(g,1)+1):
    yield (a,b,c,u,g-u)
chars=list(words(2,1))+[t for m in (4,6,8) for g in (2,1,0) for t in words(m,g)]
def sign(q):return -1 if q%2 else 1
@lru_cache(None)
def blocks(shape):
 if not shape: return [()]
 T=shape[0]
 m,g=T
 n=shape.count(T)
 rest=blocks(shape[n:])
 return [(c+b) for c in (combinations if g%2 else combinations_with_replacement)(list(words(m,g)),n) for b in rest]
def groups(rmax=6,nmax=20):
 opts=sorted([(m,g) for m in (4,6,8) for g in (2,1,0)])
 def it(b,start,shape,n):
  if not b:
   yield tuple(shape)
  else:
   for id,(m,g) in enumerate(opts):
    cost=2*m-4-g
    if id>=start and b>=cost and n>=g:
     yield from it(b-cost,id,shape+[(m,g)],n-g)
 for d in range(rmax+1):
  for a in range(min(2*nmax,6)+1):
   for shp in it(2*d-6+a,0,[],2*nmax-a):
    yield (d,tuple([(2,1)]*a)+shp)
def valid(t,tmax=100):
 a,b,c,u,v=map(sum,zip(*t)) if t else (0,)*5
 return a==c and u==v and b<=tmax
chars=sorted(chars+[(0,0,0,1,1)])
index={w:i for i,w in enumerate(chars)}
odd=[(w[3]+w[4])%2 for w in chars]
R=index[(0,0,0,1,1)]
def canonical(term):
 s=1
 for j,i in enumerate(term):
  if odd[i]:
   for k in term[:j]:
    if i==k:return 0,()
    if odd[k] and k>i:s=-s
 return s,tuple(sorted(term))
@lru_cache(None)
def powers(m):
 if not m:return (0,0,0,0,0)
 return tuple(map(sum,zip(*(chars[i] for i in m))))
@lru_cache(None)
def move(i,j,k):
 v=list(chars[i]); n=v[j]
 if not n:return None
 v[j]-=1;v[k]+=1
 if max(v[3:])>1:return None
 return n,index[tuple(v)]
def initial(shape):
 forms=[tuple(sorted(index[i] for i in m)) for m in blocks(shape) if valid(m)]
 # scalar simple root y d_x - z d_y, dot theta+ d_-.
 eqs=defaultdict(lambda:defaultdict(int))
 for f in forms:
  for n,i in enumerate(f):
   for j,k,c in [(0,1,1),(1,2,-1),(4,3,1)]:
    m=move(i,k,j)
    if not m:continue
    w,h=m;w=chars[h][j]
    s,g=canonical(f[:n]+(h,)+f[n+1:])
    # Source exponent gives the multiplicity in dK_i = w K_h.
    if s:eqs[j>=3,g][f]+=s*c*w
 return forms,list(eqs.values())
def kernel(forms,eqs):
 u={}
 for row in eqs:
  x={k:v for k,v in row.items() if v}
  while x:
   k=max(x)
   if k not in u:
    factor=F(1,x.pop(k));u[k]={i:-v*factor for i,v in x.items()};break
   factor=x.pop(k)
   for i,v in u[k].items():
    y=(x.get(i,0)+factor*v)
    if y:x[i]=y
    else:x.pop(i,None)
 r={};a=0
 for k in sorted(forms):
  if k not in u:r[k]={a:1};a+=1
  else:
   x=defaultdict(int)
   for i,v in u[k].items():
    for j,w in r[i].items():x[j]+=w*v
   r[k]={j:v for j,v in x.items() if v}
 return a,r
def choose(n,i):
 return comb(n,i) if n>=0 else sign(i)*comb(i-n-1,i)
def transfer(s,t,N,p,l,r):
 return sum(2**i*choose(N-2*p-t+r,i)*choose(p-s-l,s-t-i) for i in range(s-t+1))
scalarQ=[((1,0,1,0,0),2),((0,2,0,0,0),1)]
zero=(0,)*5
h=F(1,2)
lin=sorted(index[w] for w in words(2,1))
def change(q,idx,delta):
 v=list(q);v[idx]+=delta;return tuple(v)
def wordsum(a,b):return tuple(map(sum,zip(a,b)))
def sparse(A):
 return {k:v for k,v in A.items() if v}
def _scalar(i):return change(zero,i,1)
def _idx(i,d):return index[change(_scalar(i),3+d,1)]
@lru_cache(None)
def mainpart(E,qt):
 ans=defaultdict(int)
 for mask in range(8):
  pairs=[(_idx(i,0),_idx(2-i,1)) for i in range(3) if mask&(1<<i)]
  if not all(i in E and j in E for i,j in pairs):continue
  lst=sum(pairs,())
  rem=tuple(i for i in E if i not in lst)
  sign0,_=canonical(lst+rem)
  ans[tuple(sorted(rem+(R,)*(qt+len(pairs))))]+=sign0*(-h)**len(pairs)
 return sparse(ans)
@lru_cache(None)
def transitions(term,v):
 # term is tuple of (constant, monomial, derivative index or -1)
 out=defaultdict(int)
 if v is None:vals=[(zero,1)]+scalarQ
 else:vals=[(chars[v],1)]
 for coef,u,i in term:
  for w,cv in vals:
   n=1 if i<0 else w[i]
   if not n:continue
   a=w if i<0 else change(w,i,-1)
   x=wordsum(u,a)
   if x not in index:continue
   t=sign((u[3]+u[4])*(w[3]+w[4])+u[4]*w[3])
   out[index[x]]+=t*n*cv*coef
 return sparse(out)
@lru_cache(None)
def dOne(term,mu):
 out=defaultdict(int)
 for i in range(-1,len(mu)):
  st=1
  v=None if i<0 else mu[i]
  if v is not None and odd[v]:
   st=sign(sum(odd[j] for j in mu[:i]))
  rest=mu if i<0 else mu[:i]+mu[i+1:]
  for w,c in transitions(term,v).items():
   s,a=canonical((w,)+rest)
   if s:out[a]+=st*c*s
 return sparse(out)
def action(term,V):
 result=defaultdict(int)
 for mu,v in V.items():
  for m,c in dOne(term,mu).items():result[m]+=v*c
 return sparse(result)
def spectral(c):
 # C scalar quadratic polynomial. matrix as sym d_j, d_k.
 x=list(chain.from_iterable([i]*n for i,n in enumerate(c)))
 assert len(x)==2 and max(x)<3
 return (x[0],x[1])
def clean(v):return tuple(sorted((a,b,c) for a,b,c in v if a))
@lru_cache(None)
def op(i):
 w=chars[i];l=sum(w[:3]);u=F(1,2*l)
 tr=F(1,l*(l+1))
 out=[]
 for j in range(3):
  if w[j]:
   out.append((u*w[j],change(w,j,-1),2-j))
   if w[2-j]>(j==1):
    q=change(change(w,j,-1),2-j,-1)
    c=w[j]*(w[2-j]-(j==1))*tr
    out.append((c,q,-1))
    for k in range(3):out.append((-h*c,change(q,k,1),k))
 return clean(out)
@lru_cache(None)
def conn(d):
 out=defaultdict(int);tr=0
 for c,w,j in d:
  if j==-1 and sum(w[:3])==sum(w)==2:
   a,b=spectral(w)
   out[2-a,b]+=h*h*c;out[2-b,a]+=h*h*c
 tr=sum(v for (i,j),v in out.items() if i==j)
 G=tuple((i,j,c) for (i,j),c in out.items() if c)
 return clean(list(d)+[(-v,_scalar(j),i) for i,j,v in G]),G,tr
@lru_cache(None)
def rotate(g,d):
 out=defaultdict(int)
 for i,j,r in g:
  for c,w,k in d:
   if k==j:out[w,i]+=c*r
   if w[i]:out[change(change(w,i,-1),j,1),k]-=c*r*w[i]
 return clean((v,w,k) for (w,k),v in out.items())
def apply(dirs,V,t):
 if not dirs:return V
 d,G,tr=conn(dirs[0])
 W=action(d,V)
 if tr:
  for k,x in V.items():W[k]=(W.get(k,0)+t*tr*x)
 ans=apply(dirs[1:],W,t)
 if G and len(dirs)>1:
  for n,j in enumerate(dirs[1:],1):
   b=rotate(G,j)
   if b:
    for k,x in apply(dirs[1:n]+(b,)+dirs[n+1:],V,t).items():ans[k]=(ans.get(k,0)+x)
 return ans
def pivots(u):
 B={};ist=[]
 for m,row in sorted(u.items(),key=lambda kv:(len(kv[1]),kv[0])):
  X=dict(row)
  while X:
   k=min(X)
   if k not in B:
    a=F(1,X.pop(k));B[k]={j:-a*c for j,c in X.items()};ist.append(m);break
   c=X.pop(k)
   for i,v in B[k].items():
    val=(X.get(i,0)+v*c)
    if val:X[i]=val
    else:X.pop(i,None)
 return ist
def tests(N,p,mx):
 for s in range(mx+1):
  n=p-s;limit=2*s+p+2-N
  for d,shape in groups(limit,n):
   k,u=kernel(*initial(shape))
   if not k:continue
   r=sum(m-2 for m,g in shape)
   l=sum(g for m,g in shape)//2
   for row in pivots(u):
    E=tuple(i for i in row if i in lin)
    dirs=tuple(op(i) for i in row if i not in lin)
    yield s,d,E,dirs,l,r,row


def decode(row):
    return tuple(index[tuple(map(int,s))] for s in row.split(','))
def encode(row):
    return ','.join(''.join(map(str,chars[v])) for v in row)

def evaluate(s,row):
    """Map to test polynomials indexed by t and their tensor-factor list."""
    E=tuple(i for i in row if i in lin)
    dirs=tuple(op(i) for i in row if i not in lin)
    l=sum(sum(chars[i][3:]) for i in row)//2
    r=sum(sum(chars[i])-2 for i in row)
    delta=3+r-l
    assert 0<=delta<=2*s-7 and l<=10-s
    assert powers(row)[0]==powers(row)[2] and powers(row)[3]==powers(row)[4]
    item=defaultdict(lambda:defaultdict(F))
    for t in range(0,s+1,2):
        a=transfer(s,t,19,10,l,r)
        if not a:continue
        V=apply(dirs,mainpart(E,10-t-l),t)
        for m,c in V.items():
            if not c:continue
            key=tuple(i for i in m if i!=R)
            shape=tuple(sorted((sum(chars[i]),sum(chars[i][3:])) for i in key))
            # Unnormalised derivatives except for R^{n}/n!.
            item[t,shape][key]+=a*c*prod(factorial(n) for n in Counter(key).values())
    return item

@lru_cache(None)
def invariant_columns(t,shape):
    # A necessary set of constraints on all possible polynomial probes.
    forms,eqs=initial(shape)
    eqs.extend({m:1} for m in forms if powers(m)[1]>t)
    return kernel(forms,eqs)

def project(item):
    out=defaultdict(F)
    for (t,shape),values in sorted(item.items()):
        k,b=invariant_columns(t,shape)
        for key,a in values.items():
            if a:
                for n,v in b[key].items():out[t,shape,n]+=a*v
    return sparse(out)

def rank(rows):
    keys=sorted({k for row in rows for k in row})
    return len(keys)-kernel(keys,rows)[0]

def main():
    coeff={}
    for line in Path(__file__).with_name("witness.txt").read_text().splitlines():
        scalar,grade,words=line.split()
        row=decode(words)
        assert row==tuple(sorted(row))
        assert (int(grade), row) not in coeff
        coeff[int(grade),row]=F(scalar)
    lower=[(s,row) for s,d,E,dirs,l,r,row in tests(19,10,5)]
    assert all(row in lower or row[0]==6 for row in coeff)
    assert len(lower)==31
    rows={row:project(evaluate(*row)) for row in lower+list(coeff)}
    final=defaultdict(F)
    for row,a in coeff.items():
        for k,v in rows[row].items():final[k]+=a*v
    final=sparse(final)
    print("earlier generators by grade",dict(Counter(s for s,m in lower)))
    print("witness support by grade",dict(Counter(s for s,m in coeff)))
    print("nonzero ordered coordinates",[(k,str(v)) for k,v in sorted(final.items())])
    assert final=={(0,(),0):F(7,408),(2,(),0):F(1,8),(2,((2,1),(2,1)),0):F(1,4)}
    # The t=2 columns are independent honest polynomials, including
    # det(C) R^8/8!, so detection there is exact.
    for cutoff in (4,2,0):
        restrict=lambda v:{k:w for k,w in v.items() if k[0]>=cutoff}
        prior=[restrict(rows[key]) for key in lower]
        r0,r1=rank(prior),rank(prior+[restrict(final)])
        print("cutoff",cutoff,"prior rank",r0,"augmented rank",r1)
        assert (r0,r1)==({4:(23,23),2:(26,27),0:(26,27)}[cutoff])
    print('exact d4 witness passed')
if __name__=='__main__':main()
