"""Exact dual verification, using a prime only to select an upper spanning list."""
from check import *
P=2**61-1
def modkernel(forms,eqs):
 u={}
 for row in eqs:
  x={k:v%P for k,v in row.items() if v%P}
  while x:
   k=max(x)
   if k not in u:
    factor=pow(x.pop(k),-1,P);u[k]={i:-v*factor%P for i,v in x.items()};break
   factor=x.pop(k)
   for i,v in u[k].items():
    y=(x.get(i,0)+factor*v)%P
    if y:x[i]=y
    else:x.pop(i,None)
 r={};a=0
 for k in sorted(forms):
  if k not in u:r[k]={a:1};a+=1
  else:
   x=defaultdict(int)
   for i,v in u[k].items():
    for j,w in r[i].items():x[j]+=w*v
   r[k]={j:v%P for j,v in x.items() if v%P}
 return a,r
def modpivots(u):
 B={};ist=[]
 for m,row in sorted(u.items(),key=lambda kv:(len(kv[1]),kv[0])):
  X=dict(row)
  while X:
   k=min(X)
   if k not in B:
    a=pow(X.pop(k),-1,P);B[k]={j:-a*c%P for j,c in X.items()};ist.append(m);break
   c=X.pop(k)
   for i,v in B[k].items():
    val=(X.get(i,0)+v*c)%P
    if val:X[i]=val
    else:X.pop(i,None)
 return ist
def readdual(N,p,mx):
    probes={}
    for line in Path(__file__).with_name(f'dual{N}.txt').read_text().splitlines():
        token,coef,word=line.split()
        t=int(token)
        r=decode(word) if word!='-' else ()
        assert r==tuple(sorted(r)) and canonical(r)[0]==1
        x,y,z,u,v=powers(r)
        assert t in range(0,mx+1,2) and y<=t and x==z and u==v and u<=p-t
        assert R not in r and F(coef)
        assert (t,r) not in probes
        probes[t,r]=F(coef)
    assert probes[0,()]==1
    # Verify every raising coefficient by exact differentiation of
    # just the supplied support, including unlisted targets.
    eq=defaultdict(F)
    for (t,r),a in probes.items():
        for n,i in enumerate(r):
            for j,k,c in [(0,1,1),(1,2,-1),(4,3,1)]:
                m=move(i,k,j)
                if not m:continue
                _,h=m
                s,g=canonical(r[:n]+(h,)+r[n+1:])
                if s:eq[t,j>=3,g]+=s*c*chars[h][j]*a
    assert not sparse(eq)
    print("verified",len(probes),"rational coefficients")
    return {(t,tuple(sorted(r+(R,)*(p-t-powers(r)[3])))):a*prod(factorial(n) for n in Counter(r).values()) for (t,r),a in probes.items()}

@lru_cache(None)
def select(shape):
    forms,eq=initial(shape)
    k,u=modkernel(forms,eq)
    chosen=modpivots(u)
    assert len(chosen)==k
    return chosen

def verify(N,p,mx):
    print("SO",N,"S exponent",p,"through grade",mx,flush=True)
    probes=readdual(N,p,mx)
    tally=Counter()
    listing=[]
    for s in range(mx+1):
        for d,shape in groups(2*s+p+2-N,p-s):
            chosen=select(shape)
            # A rational vector in the kernel, zero on the chosen
            # coordinates, would give a primitive integral vector
            # and a nonzero mod-P vector. The pivot test excludes it.
            for row in chosen:
                listing.append(str(s)+" "+(encode(row) or "-"))
                E=tuple(i for i in row if i in lin)
                dirs=tuple(op(i) for i in row if i not in lin)
                l=sum(g for m,g in shape)//2
                r=sum(m-2 for m,g in shape)
                val=F()
                for t in range(0,s+1,2):
                    a=transfer(s,t,N,p,l,r)
                    if not a:continue
                    V=apply(dirs,mainpart(E,p-t-l),t)
                    val+=a*sum(c*probes.get((t,m),0) for m,c in V.items())
                assert val==0,(s,d,encode(row),val)
                tally[s,d]+=1
    assert listing==Path(__file__).with_name(f'rows{N}.txt').read_text().splitlines()
    print("all relation residuals zero",sum(tally.values()),sorted(tally.items()))
    print("normalized target response",probes[0,(R,)*p])
    assert sum(tally.values())=={19:245,25:913,26:966}[N]
if __name__=='__main__':
    for args in [(19,10,6),(25,13,8),(26,14,8)]:
        verify(*args)
