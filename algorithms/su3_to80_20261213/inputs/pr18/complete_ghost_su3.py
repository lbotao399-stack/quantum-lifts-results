"""Complete literal pure-ghost complex at target dotted charge (3,2).
Reuse the earlier scalar ideal and exact rational/finite-prime arithmetic.
"""
from collections import Counter,defaultdict
from itertools import product,combinations_with_replacement as cwr
from next_su3 import F,W,add,wt,rank_sparse,quotient,ck,mult,ch
def ghost():
    S=[(a,b) for a in range(4) for b in range(3) if 0<a+b<=3]
    jets=[(a,b,k) for a,b in S for k in range(8)]
    rules=[]
    for a,b,k in jets:
        d=[]
        for s,t in cwr(range(len(S)),2):
            if add(S[s],S[t])!=(a,b):continue
            for i,j,v in F[k]:
                if s<t or i<j:d.append((8*s+i,8*t+j,v))
        rules.append(d)
    spaces={l:[] for l in (3,4,5)}
    def en(start,a,b,w):
        if a==b==0:
            if len(w) in spaces:spaces[len(w)].append(w)
            return
        if len(w)==5:return
        for j in range(start,len(jets)):
            x,y,_=jets[j]
            if x<=a and y<=b:en(j+1,a-x,b-y,w+(j,))
    en(0,3,2,())
    assert list(map(len,spaces.values()))==[2208,4032,1568]
    def weight(w):return wt(tuple(j%8 for j in w))
    def diff(w):
        out=Counter()
        for t,j in enumerate(w):
            for a,b,v in rules[j]:
                s=w[:t]+(a,b)+w[t+1:]
                if len(set(s))!=len(s):continue
                out[tuple(sorted(s))]+=v*(-1)**(t+sum(x>y for i,x in enumerate(s) for y in s[i+1:]))
        return {w:v for w,v in out.items() if v}
    ds={l:{w:diff(w) for w in spaces[l]} for l in (3,4)}
    # Independent bit-crossing signs and all ordered splits, with factor 1/2.
    def bitmul(a,b):
        if a&b:return 0,0
        inv=sum((b&((1<<i)-1)).bit_count() for i in range(a.bit_length()) if a>>i&1)
        return a|b,(-1)**inv
    for l,cols in ds.items():
        for w,c in cols.items():
            out=Counter()
            for t,j in enumerate(w):
                a,b,k=jets[j];left=sum(1<<i for i in w[:t]);right=sum(1<<i for i in w[t+1:])
                for s,u in product(range(len(S)),repeat=2):
                    if add(S[s],S[u])!=(a,b):continue
                    for i,v,f in F[k]:
                        z,sg=bitmul(left,1<<(8*s+i));z,sg2=bitmul(z,1<<(8*u+v));z,sg3=bitmul(z,right)
                        if sg*sg2*sg3:out[z]+=(-1)**t*sg*sg2*sg3*f
            assert {z:v for z,v in out.items() if v}=={sum(1<<i for i in x):2*v for x,v in c.items()}
    for w,c in ds[3].items():
        out=Counter()
        for x,v in c.items():
            for y,u in ds[4][x].items():out[y]+=u*v
        assert not any(out.values())
    rows={l:defaultdict(list) for l in spaces}
    for l,ws in spaces.items():
        for w in ws:rows[l][weight(w)].append(w)
    ranks={}
    for l in (3,4):
        ranks[l]={w:rank_sparse([ds[l][x] for x in ws],0) for w,ws in rows[l].items()}
        for p in (1000003,1000033):
            assert ranks[l]=={w:rank_sparse([ds[l][x] for x in ws],p) for w,ws in rows[l].items()}
    assert [sum(ranks[l].values()) for l in (3,4)]==[1881,1568]
    h=Counter({w:len(ws)-ranks[3].get(w,0)-ranks[4].get(w,0) for w,ws in rows[4].items()})
    assert min(h.values())>=0 and sum(h.values())==583 and ck(h)==1
    assert ck(mult(Counter({w:len(ws) for w,ws in rows[4].items()}),mult(ch(5,False),ch(2,False))))==4599
    return +h
if __name__=='__main__':
    h=ghost()
    print('Pure ghost dimensions 2208,4032,1568; ranks 1881,1568; H dimension 583')
    residual=ck(mult(h,quotient(5,2)))
    assert residual==90
    assert 16141-1665-90-110-80==14196
    print('Pure-ghost residual upper bound 90; full H upper bound 280; full incoming rank lower bound 14196')
