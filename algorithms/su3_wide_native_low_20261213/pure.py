"""Full ordinary pure-dotted weights. No conjugation-parity splitting or projection."""
from collections import Counter
from functools import lru_cache as cache
from itertools import combinations, permutations, product
import json, sys, time, os

def sign(s):return (-1)**sum(a>b for i,a in enumerate(s) for b in s[i+1:])
@cache(None)
def canon(traces):
    out=[];sg=1
    for w in traces:
        n=len(w)
        if n<2:return 0,()
        r=min(w[i:]+w[:i] for i in range(n))
        phases={(-1)**(i*(n-i)) for i in range(n) if w[i:]+w[:i]==r}
        if len(phases)>1:return 0,()
        sg*=phases.pop();out.append(r)
    for i,u in enumerate(out):
        for v in out[i+1:]:
            if len(u)%2 and len(v)%2:
                if u==v:return 0,()
                if u>v:sg=-sg
    return sg,tuple(sorted(out))
@cache(None)
def perms(n):return tuple(p for p in permutations(range(n)) if all(i!=v for i,v in enumerate(p)))
@cache(None)
def cycles(p):
    seen=set();out=[]
    for i in range(len(p)):
        if i in seen:continue
        w=[]
        while i not in seen:seen.add(i);w.append(i);i=p[i]
        out.append(tuple(w))
    return tuple(out)
def contraction(p,ls):
    cy=cycles(p)
    sg,w=canon(tuple(tuple(ls[i] for i in c) for c in cy))
    return sg*sign(tuple(i for c in cy for i in c)),w

def contents(weight,n):
    a,b=weight;letters=tuple((i,j) for i in range(a+1) for j in range(b+1) if i+j)
    def rec(a,b,n,start,ls):
        if n==0:
            if a==b==0:yield ls
            return
        if a+b<n:return
        for k in range(start,len(letters)):
            i,j=letters[k]
            if i>a:break
            if j<=b and a+b-i-j>=n-1:yield from rec(a-i,b-j,n-1,k,ls+((i,j),))
    yield from rec(a,b,n,0,())

roots=((1,0),(0,1),(1,1),(-1,0),(0,-1),(-1,-1),(0,0),(0,0))
chars=[Counter((sum(roots[i][0] for i in S),sum(roots[i][1] for i in S)) for S in combinations(range(8),m)) for m in range(9)]
weyl=Counter()
for k in range(4):
    for S in combinations(roots[:3],k):weyl[sum(x[0] for x in S),sum(x[1] for x in S)]+=(-1)**k
@cache(None)
def finite_dim(shape):
    c={(0,0):1}
    for m in shape:
        z=Counter()
        for (a,b),v in c.items():
            for (i,j),u in chars[m].items():z[a+i,b+j]+=v*u
        c=z
    return sum(c.get(r,0)*v for r,v in weyl.items())

class Rank:
    def __init__(self,p):self.p=p;self.e={}
    def add(self,v):
        p=self.p;v={i:x%p for i,x in v.items() if x%p}
        while v:
            k=min(v);c=v[k]
            if k not in self.e:
                inv=pow(c,-1,p);self.e[k]={i:x*inv%p for i,x in v.items()};return 1
            for i,x in self.e[k].items():
                a=(v.get(i,0)-c*x)%p
                if a:v[i]=a
                else:v.pop(i,None)
        return 0
    def __len__(self):return len(self.e)

alternating=tuple((p,sign(p)) for p in permutations(range(4)))

def space(weight,n,p,method):
    words=[];rels=[];dim=0;relation_checks=0
    for ls in contents(weight,n):
        anchors={}
        for perm in perms(n):
            s,w=contraction(perm,ls)
            if s:anchors.setdefault(w,perm)
        local=sorted(anchors);ix={w:i for i,w in enumerate(local)}
        d=finite_dim(tuple(sorted(Counter(ls).values())))
        dim+=d;need=len(local)-d
        assert need>=0,(ls,d,len(local))
        rank=Rank(p);selected=[]
        if need:
            cuts=list(combinations(range(n),4)); aa=[anchors[w] for w in local]
            for cut in cuts:
                for a in aa:
                    v=Counter()
                    for order,sg in alternating:
                        perm=list(a)
                        if method:
                            for i,j in zip(cut,order):perm[cut[j]]=a[i]
                        else:
                            for i,j in zip(cut,order):perm[i]=a[cut[j]]
                        s,w=contraction(tuple(perm),ls)
                        if s:v[ix[w]]+=sg*s
                    relation_checks+=1
                    if rank.add(v):selected.append({len(words)+i:c for i,c in v.items() if c})
                    if len(rank)==need:break
                if len(rank)==need:break
            assert len(rank)==need,(ls,len(rank),need)
        words.extend(local);rels.extend(selected)
    assert len(set(words))==len(words) and len(words)-len(rels)==dim
    return words,rels,dim,relation_checks

@cache(None)
def differential(w,method):
    out=Counter();offset=0
    for i,tr in enumerate(w):
        for j,(a,b) in enumerate(tr):
            if method:
                splits=[((a-u,b-v),(u,v)) for u in range(a+1) for v in range(b+1) if 0<u+v<a+b]
            else:splits=[((u,v),(a-u,b-v)) for u in range(a+1) for v in range(b+1) if 0<u+v<a+b]
            for x,y in splits:
                s,z=canon(w[:i]+(tr[:j]+(x,y)+tr[j+1:],)+w[i+1:])
                if s:out[z]+=s*(-1)**(offset+j)
        offset+=len(tr)
    return {k:v for k,v in out.items() if v}

def wedge(a,b):
    if a&b:return 0,0
    s=1;x=a
    while x:
        low=x&-x;x-=low
        if (b&(low-1)).bit_count()%2:s=-s
    return s,a|b

def cartan(w,letters,method):
    result={0:1}
    for tr in w:
        t=Counter()
        for colour in range(3):
            choices=[[(2*letters[x]+colour,1)] if colour<2 else [(2*letters[x],-1),(2*letters[x]+1,-1)] for x in tr]
            for seq in product(*choices):
                idx=tuple(i for i,c in seq)
                if len(set(idx))!=len(idx):continue
                mask=sum(1<<i for i in idx)
                c=sign(idx)
                for i,u in seq:c*=u
                t[mask]+=c
        z=Counter()
        for a,c in result.items():
            for b,d in t.items():
                s,m=wedge(a,b)
                if s:z[m]+=s*c*d
        result={m:c for m,c in z.items() if c}
    return result

def bigrank(cols,p):
    import subprocess
    ids={k:i for i,k in enumerate(sorted({k for c in cols for k in c}))}
    inp=f"{len(ids)} {len(cols)} {p}\n"+"\n".join(str(len(c))+" "+" ".join(f"{ids[i]} {v}" for i,v in c.items()) for c in cols)+"\n"
    return int(subprocess.run([os.environ.get("SU3_RANK","/tmp/rank")],input=inp,text=True,capture_output=True,check=True).stdout)

def run(weight,p,method,lo,hi):
    spaces={}
    for n in range(lo-1,hi+2):
        t=time.time();spaces[n]=space(weight,n,p,method);print('space',weight,n,[len(spaces[n][0]),len(spaces[n][1]),spaces[n][2],spaces[n][3]],round(time.time()-t,2),file=sys.stderr,flush=True)
    letters={(a,b):i for i,(a,b) in enumerate(((a,b) for a in range(weight[0]+1) for b in range(weight[1]+1) if a+b))}
    incoming={};joint={};outs={};squared={}
    for n in range(lo-1,hi+1):
        t=time.time();ws,rs,d,_=spaces[n];v,rv,dv,_=spaces[n+1];ix={w:i for i,w in enumerate(v)}
        raw=[];stack=[];checks=0
        for w in ws:
            dw=differential(w,method);col={ix[z]:c for z,c in dw.items()};raw.append(col)
            if n>=lo:
                c=cartan(w,letters,method);stack.append(dict(col)|{len(v)+m:x for m,x in c.items()})
                d2=Counter()
                for z,x in dw.items():
                    for u,y in differential(z,method).items():d2[u]+=x*y
                assert not any(d2.values());checks+=1
        incoming[n+1]=bigrank(rv+raw,p)-len(rv);outs[n]=incoming[n+1]
        if n>=lo:joint[n]=bigrank(rv+stack,p)-len(rv);squared[n]=checks
        print('map',weight,n,outs[n],joint.get(n),round(time.time()-t,2),file=sys.stderr,flush=True)
    return {'weight':weight,'prime':p,'method':method,'spaces':{n:{'stable':len(ws),'relations':len(rs),'finite':d,'relation_checks':c} for n,(ws,rs,d,c) in spaces.items()},'rows':[{'length':n,'incoming_lower':incoming[n],'outgoing_lower':outs[n],'joint_lower':joint[n],'cohomology_upper':spaces[n][2]-incoming[n]-outs[n],'cartan_kernel_upper':spaces[n][2]-incoming[n]-joint[n],'stable_squared_checks':squared[n]} for n in range(lo,hi+1)]}
if __name__=='__main__':
    a,b,p,m,lo,hi=map(int,sys.argv[1:]);print(json.dumps(run((a,b),p,m,lo,hi),indent=2))
