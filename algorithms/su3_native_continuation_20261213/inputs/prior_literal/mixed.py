"""Full ordinary weight with one even scalar slot, or no scalar slots."""
from collections import Counter
from functools import lru_cache as cache
from itertools import combinations, permutations, product
import json, sys, time
from pure import sign, perms, cycles, finite_dim, Rank, alternating, wedge, bigrank

def odd(x):return 1-x[2]
def parity(w):return sum(map(odd,w))%2
@cache(None)
def canon(traces):
    out=[];sg=1
    for w in traces:
        n=len(w)
        if n<2:return 0,()
        r=min(w[i:]+w[:i] for i in range(n))
        phases={(-1)**(parity(w[:i])*parity(w[i:])) for i in range(n) if w[i:]+w[:i]==r}
        if len(phases)>1:return 0,()
        sg*=phases.pop();out.append(r)
    for i,u in enumerate(out):
        for v in out[i+1:]:
            if parity(u) and parity(v):
                if u==v:return 0,()
                if u>v:sg=-sg
    return sg,tuple(sorted(out))
def contraction(p,ls):
    cy=cycles(p)
    sg,w=canon(tuple(tuple(ls[i] for i in c) for c in cy))
    return sg*sign(tuple(i for c in cy for i in c if odd(ls[i]))),w

def contents(weight,n):
    a,b,t=weight;letters=tuple((i,j,k) for i in range(a+1) for j in range(b+1) for k in range(t+1) if i+j+k)
    def rec(a,b,t,n,start,ls):
        if n==0:
            if a==b==t==0:yield ls
            return
        if a+b+t<n:return
        for k in range(start,len(letters)):
            i,j,u=letters[k]
            if i>a:break
            if j<=b and u<=t and a+b+t-i-j-u>=n-1:yield from rec(a-i,b-j,t-u,n-1,k,ls+((i,j,u),))
    yield from rec(a,b,t,n,0,())

def space(weight,n,p,method):
    words=[];rels=[];dim=0;relation_checks=0
    for ls in contents(weight,n):
        anchors={}
        for perm in perms(n):
            s,w=contraction(perm,ls)
            if s:anchors.setdefault(w,perm)
        local=sorted(anchors);ix={w:i for i,w in enumerate(local)}
        # At most one scalar occurs; its symmetric first power has the
        # same adjoint character as an exterior first power.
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
        for j,(a,b,t) in enumerate(tr):
            splits=[((u,v,k),(a-u,b-v,t-k)) for u in range(a+1) for v in range(b+1) for k in range(t+1) if 0<u+v+k<a+b+t]
            if method:splits.reverse()
            for x,y in splits:
                s,z=canon(w[:i]+(tr[:j]+(x,y)+tr[j+1:],)+w[i+1:])
                if s:out[z]+=s*(-1)**(offset+parity(tr[:j])+x[2])
        offset+=parity(tr)
    return {k:v for k,v in out.items() if v}

def cartan(w,letters,method):
    result={(0,-1):1}
    for tr in w:
        t=Counter()
        for colour in range(3):
            choices=[[(2*letters[x]+colour,1)] if colour<2 else [(2*letters[x],-1),(2*letters[x]+1,-1)] for x in tr]
            for seq in product(*choices):
                idx=tuple(i for (i,c),x in zip(seq,tr) if odd(x))
                if len(set(idx))!=len(idx):continue
                even=next((i for (i,c),x in zip(seq,tr) if not odd(x)),-1)
                mask=sum(1<<i for i in idx)
                c=sign(idx)
                for i,u in seq:c*=u
                t[mask,even]+=c
        z=Counter()
        for (a,e),c in result.items():
            for (b,f),d in t.items():
                s,m=wedge(a,b)
                if s:
                    assert e==-1 or f==-1
                    z[m,max(e,f)]+=s*c*d
        result={m:c for m,c in z.items() if c}
    return {mask*(2*len(letters)+1)+even+1:c for (mask,even),c in result.items()}

def run(weight,p,method,lo,hi):
    assert weight[2] in (0,1)
    spaces={}
    for n in range(lo-1,hi+2):
        t=time.time();spaces[n]=space(weight,n,p,method);print('space',weight,n,[len(spaces[n][0]),len(spaces[n][1]),spaces[n][2],spaces[n][3]],round(time.time()-t,2),file=sys.stderr,flush=True)
    letters={l:i for i,l in enumerate(((a,b,t) for a in range(weight[0]+1) for b in range(weight[1]+1) for t in range(weight[2]+1) if a+b+t))}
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
    a,b,t,p,m,lo,hi=map(int,sys.argv[1:]);print(json.dumps(run((a,b,t),p,m,lo,hi),indent=2))
