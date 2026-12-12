from records import *
from itertools import permutations,product,combinations
import numpy as np
import gzip
from flint import nmod_mat
# three-flavour elementary tensors of highest weight lambda in A copies of 3 and B copies of its dual
def signs(u):return -1 if sum(int(i>j) for j0,i in enumerate(u) for j in u[j0+1:])%2 else 1
def parts(seq,k):
 if not seq: yield ();return
 for ps in combinations(seq[1:],k-1):
  pick=(seq[0],)+ps
  for rest in parts(tuple(i for i in seq if i not in pick),k):yield (pick,)+rest
def diagrams(a,b):
 k=min(b,(2*a+b-6)//3)
 assert 0<=k<=min(a,b)
 d=(a-b-3)//3
 assert (a-b-3)%3==0 and d>=-2
 for rhs in combinations(tuple(range(a,a+b)),k):
  for lhs in permutations(tuple(range(a)),k):
   xs=tuple(i for i in range(a) if i not in lhs)
   ys=tuple(i for i in range(a,a+b) if i not in rhs)
   if d>=0:
    assert not ys
    for high in combinations(xs,3):
     for det in parts(tuple(i for i in xs if i not in high),3):
      yield tuple(zip(lhs,rhs)),det,()
   else:
    for eps in parts(ys,2):
     yield tuple(zip(lhs,rhs)),(),eps
def highest(a,b):
 piv={}
 cols=[]
 labels=list(w for w in product(range(3),repeat=a+b) if all(w[:a].count(i)-w[a:].count(i)==(3 if i==0 else 0)+(a-b-3)//3 for i in range(3)))
 rank=spec(tuple([((1,0),a),((2,0),b)]),(0,0,(a+2*b-3)//3+3,(a+2*b-3)//3,(a+2*b-3)//3))[1]
 idx={w:i for i,w in enumerate(labels)}
 for match,det,eps in diagrams(a,b):
  c=np.zeros(len(labels),dtype=np.int64)
  for pairs in product(range(3),repeat=len(match)):
   for tmp in product(permutations(range(3)),repeat=len(det)):
    for tmp2 in product(permutations([1,2]),repeat=len(eps)):
     v=[0]*(a+b)
     for (u,w),i in zip(match,pairs):v[u]=v[w]=i
     for group,data in zip(det+eps,tmp+tmp2):
      for x,i in zip(group,data):v[x]=i
     s=(-1)**sum(v[a:])*math.prod(signs(t) for t in tmp+tmp2)
     c[idx[tuple(v)]]=s
  reduced=c.copy()
  while True:
   nz=np.flatnonzero(reduced)
   if not len(nz):break
   j=nz[0]
   if j not in piv:
    piv[j]=reduced*pow(int(reduced[j]),-1,P)%P
    cols.append(c)
    break
   reduced=(reduced-reduced[j]*piv[j])%P
  if len(cols)==rank:break
 assert len(cols)==rank
 return np.array([[1<<i for i in w[:a]]+[7^(1<<i) for i in w[a:]] for w in labels],dtype=np.int32),np.array(cols,dtype=np.int64)
def dot(degrees):
 n=sum(degrees)//2
 words=[w for w in product(*(range(t+1) for t in degrees)) if sum(w)==n]
 nxt=[w for w in product(*(range(t+1) for t in degrees)) if sum(w)==n+1]
 a=nmod_mat(len(nxt),len(words),P)
 for j,w in enumerate(words):
  for i,b in enumerate(degrees):
   if w[i]<b:a[nxt.index(w[:i]+(w[i]+1,)+w[i+1:]),j]=w[i]+1
 mat,r=a.nullspace()
 h=np.array([[int(mat[i,j]) for i in range(len(words))] for j in range(r)],dtype=np.int64)
 g=np.array([math.prod(math.comb(k,u) for k,u in zip(degrees,w)) for w in words],dtype=np.int64)
 return np.array(words,dtype=np.int32),h,g
def dual(h,g):
 gram=((h*g)@h.T)%P
 inv=nmod_mat(gram.tolist(),P).inv()
 c=np.array(inv.tolist(),dtype=np.int64)
 return c@(h*g%P)%P
@lru_cache(14)
def flavour(a,b):
 wf,hf=highest(a,b)
 return wf,hf,dual(hf,np.ones(len(wf),np.int64))
def alph(mu,L):
 # A letter of weight w occurs iff the remaining weight fits exactly L-1 nonempty slots,
 # each with at most one theta of each species and arbitrary dotted degrees.
 def allwords(length):
  return sorted(x for x in letters_up_to(mu[0],mu[1])
   if sum(mu)-sum(x[:2])-len(x[2])>=length-1 and
      all(0<=mu[i+2]-(i in x[2])<=length-1 for i in range(3)))
 return allwords(L)
def make(order,t):
 plan=plans[order-1]
 mu=tuple(plan['mu'])
 target=plan['targets'][t]
 shp=tuple((tuple(k),n) for k,n in target['profile'])
 spec0=tuple(s*8+d for (s,d),n in shp for i in range(n))
 a=sum(q//8==1 for q in spec0);b=sum(q//8==2 for q in spec0)
 fv,fh,fd=flavour(a,b)
 dv,dh,dg=dot(tuple(s%8 for s in spec0))
 dd=dual(dh,dg)
 h=np.kron(fh,dh)%P
 d=np.kron(fd,dd)%P
 assert tuple(reversed(h.shape))==spec(shp,mu)
 assert np.array_equal(h@d.T%P,np.eye(len(h),dtype=np.int64))
 # native letter encoding integer
 allletters=[]
 for w in fv:
  i=iter(w)
  lts=[next(i) if q//8 in (1,2) else (7 if q//8==3 else 0) for q in spec0]
  allletters.append(1+np.array(lts,dtype=np.int32)+8*(dv+5*(np.array(spec0,dtype=np.int32)%8-dv)))
 allletters=np.vstack(allletters)
 degree=target['fermions']
 k=degree+2
 points=math.ceil((target['dimension']+32)/math.comb(k,degree))
 if order==1:
  base=sorted(L for L in letters_up_to(2,2) if sum(L[:2])<=2)
  seed=2026111791+1009*t
 else:
  base=alph(mu,9)
  seed=2026111723+7919*t
 frame=Frame(3,points,k,[degree],base,seed=seed,p=P)
 heads=next(q for q in iv['targets'] if q['equation']==order and q['target']==t)['matrices']
 rows=[]
 for kind,src,_,count,width,sha in heads:
  order2=kind=='second_Q0'
  start=(28311 if order2 else 0)+sum(v['dimension'] for v in plans[int(order2)]['sources'][:src])
  rows+=list(range(start,start+count))
 rows.append(77639)
 pos={letter(x):val for x,(odd,val) in frame.L.items()}
 needed=sorted(set(allletters.ravel().tolist()))
 assert set(needed)<=pos.keys()
 path=Path(f'work/{order}-{t}.raw')
 pack=lambda a:np.asarray(a,dtype='<i4').tobytes()
 with path.open('wb') as f:
  f.write(pack([len(spec0),len(needed),points,k,degree,*h.shape,len(rows)]))
  f.write(pack(spec0)+pack(rows))
  f.write(pack(allletters)+pack((h.T+P//2)%P-P//2)+pack((d.T+P//2)%P-P//2))
  for l in needed:
   data=pos[l].reshape(points,-1).T
   f.write(pack([l,data.shape[0]]))
   f.write(pack((data+P//2)%P-P//2))
 print(order,t,points,k,len(needed),h.shape,np.count_nonzero(h),path.stat().st_size,flush=True)
if __name__=='__main__':
 if len(sys.argv)>1:make(*map(int,sys.argv[1:]))
 else:
  for o in (1,2):
   for t in plans[o-1]['targets']:make(o,t['index'])
