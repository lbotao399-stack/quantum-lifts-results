"""Independent exact checks on the path domain, the complete raising kernel and the character."""
from collections import Counter
from functools import cache
from itertools import permutations,product
import characters as ch

def odd(x):return 1-(x.bit_count()&1)
def parity(w):return sum(map(odd,w))&1
def flip(w):
    d=sum(map(odd,w))
    return (-1)**(len(w)+d*(d-1)//2)

@cache
def path_char(length):
    ans=Counter()
    for t in product(range(1,16),repeat=length):
        if sum(x.bit_count()-1 for x in t)>2:continue
        if t>t[::-1] or (t==t[::-1] and flip(t)<0):continue
        w=tuple(sum(x>>i&1 for x in t) for i in range(4))
        ans[w]+=1
    return ans

def highest_first(r):
    # Exactly r ordinary two-blocks and one three-block, at total excess two.
    # Build symmetric and exterior powers from their Adams operation recurrence.
    z=(0,0,0,0)
    series=[Counter({z:1})]
    for n in range(1,r+1):
        a=Counter()
        for k in range(1,n+1):
            for u,c in path_char(2).items():
                j=sum(u)-2
                if j*k>2:continue
                for v,m in series[n-k].items():
                    w=tuple(x*k+y for x,y in zip(u,v))
                    if sum(w)<=2*n+2 and max(w[1:])<=5:
                        a[w]+=c*m*(-1)**((k-1)*j)
        assert all(x%n==0 and x>=0 for x in a.values())
        series.append(Counter({w:x//n for w,x in a.items() if x}))
    size=rank=0
    for p in permutations(range(4)):
        c=[b+p[i]-i for i,b in enumerate((2*r-1,2,2,2))]
        t=sum(m*series[-1][tuple(b-x for b,x in zip(c,u))] for u,m in path_char(3).items())
        if p==tuple(range(4)):size=t
        rank+=t*(-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])
    return size,rank

@cache
def raised_path(t,ring):
    out=[]
    for i,x in enumerate(t):
        for j in range(1,4):
            if (x>>(j-1))&3!=2:continue
            b=t[:i]+(x-(1<<(j-1)),)+t[i+1:]
            u=b[::-1]
            if u==b and flip(b)<0:continue
            # A ring spectator here always has length two.
            assert not ring or len(b)==2
            out.append((j,min(b,u),1 if b<=u else flip(b)))
    return out

def raised(a):
    out=Counter()
    for i,t in enumerate(a):
        for j,u,m in raised_path(t,i==0):
            b=a[:i]+(u,)+a[i+1:]
            if i and parity(u):
                odd=[x for x in b[1:] if parity(x)]
                if len(odd)!=len(set(odd)):continue
                m*=(-1)**sum(x>y for k,x in enumerate(odd) for y in odd[k+1:])
            out[j,b[0],tuple(sorted(b[1:]))]+=m
    return [(k,c) for k,c in out.items() if c]

def check_domain(r,inc,e,dom,h):
    c=(2*r,3,3,0) if inc else (2*r-1,2,2,2)
    assert len(set(dom))==len(dom)
    if (inc,e)==(0,1):assert highest_first(r)==(len(dom),len(h))
    active=sorted(set(j for a in h for j in a))
    cache={}
    for j in active:
        a=tuple(tuple(int(x,16) for x in t) for t in dom[j].split('.')[1:])
        assert len(a)==r+2 and len(a[0]) in (0,2)
        assert sum(map(len,a))==2*r+2+e and min(map(len,a[1:]))>=2
        assert tuple(sum(x>>i&1 for t in a for x in t) for i in range(4))==c
        assert all(t<t[::-1] or (t==t[::-1] and flip(t)==1) for t in a)
        assert a[1:]==tuple(sorted(a[1:]))
        assert all(u!=v or not parity(u) for u,v in zip(a[1:],a[2:]))
        cache[j]=raised(a)
    last=-1
    for v in h:
        assert max(v)>last and v[max(v)]
        last=max(v)
        w=Counter()
        for j,c in v.items():
            for t,b in cache[j]:w[t]+=b*c
        assert not any(w.values())
    return dict(active=len(active),independent_highest=len(h),complete_boundary=(inc,e)==(0,1))

def confirm_character(r,dims):
    # Recompute the symmetric-group character after conjugating every Young shape.
    # Remove largest cycles first and derive rim hook signs by a shifted-exponent determinant.
    @cache
    def alt(b,cy):
        if not cy:return int(b==tuple(range(len(b)-1,-1,-1)))
        k=cy[0]
        ans=0
        for i,x in enumerate(b):
            if x<k or x-k in b:continue
            y=b[:i]+(x-k,)+b[i+1:]
            neg=sum(t>x-k for t in b[i+1:])
            ans+=(-1)**neg*alt(tuple(sorted(y,reverse=True)),cy[1:])
        return ans
    original=ch.total
    @cache
    def reverse(c,r):
        n=sum(c)//2
        shapes=ch.pair_shapes(n,r)
        cols=[tuple(2*sum(x>=i for x in t) for i in range(1,max(t)+1))
              for t in ch.parts(n) if 2*r<2*len(t)<=n]
        assert len(shapes)==len(cols)
        cyc=c
        return (-1)**len(c)*sum(alt(tuple(x+len(t)-1-i for i,x in enumerate(t)),cyc) for t in cols)
    ch.total=reverse
    ch.trace.cache_clear();ch.mult.cache_clear();ch.chi.cache_clear()
    try:
        assert dims==[list(z) for z in (ch.ideal(r,True),ch.ideal(r,False),ch.terminal(r))]
    finally:
        ch.total=original
        ch.trace.cache_clear();ch.mult.cache_clear();alt.cache_clear()
