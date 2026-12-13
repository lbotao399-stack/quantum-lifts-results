"""Two independent exact weight counts, without a projector or cohomology dimension inference."""
from functools import cache
from pathlib import Path
import json, hashlib
ROOT=Path(__file__).resolve().parents[2]
ROUTE=ROOT/'algorithms/performance_completion_20261212/second_order_route.json'
def partitions(n,m=None):
    if not n:
        yield ()
        return
    for k in range(min(n,m if m is not None else n),1-1,-1):
        for p in partitions(n-k,k):yield (k,)+p
def highest(p):
    return tuple((p+(0,0))[:2])+tuple(max(0,sum(x>=j for x in p)-2) for j in (1,2,3))
def hook(p):return len(p)<3 or p[2]<=3
def tableaux(p,w):
    cells=[(i,j) for i,n in enumerate(p) for j in range(n)]
    a=[[-1]*n for n in p]; left=list(w)
    def rec(k):
        if k==len(cells):return 1
        i,j=cells[k];l=a[i][j-1] if j else -1;u=a[i-1][j] if i else -1
        count=0
        for t in range(max(l,u,0),5):
            if not left[t] or (l==t and t>=2) or (u==t and t<2):continue
            left[t]-=1;a[i][j]=t;count+=rec(k+1);left[t]+=1
        return count
    return rec(0)
def strip_count(p,w):
    @cache
    def rec(q,i):
        if i<0:return int(not any(q))
        def sub(k,z,left):
            if k==len(q):
                if left or (i<2 and any(z[j]<q[j+1] for j in range(len(q)-1))):return 0
                return rec(z,i-1)
            low=max(0,q[k]-left,q[k]-1 if i>=2 else 0)
            high=min(q[k],z[-1] if z else q[k])
            return sum(sub(k+1,z+(x,),left-q[k]+x) for x in range(low,high+1))
        return sub(0,(),w[i])
    return rec(p,4)
def run():
    src=[p for p in partitions(14) if hook(p)]
    tgt={highest(p):p for p in partitions(12) if hook(p)}
    shift=(2,2,-2,-2,-2)
    pairs=[(p,tgt[h]) for p in src if (h:=tuple(a+b for a,b in zip(highest(p),shift))) in tgt]
    assert len(src)==130 and len(pairs)==5
    assert set(pairs)=={((5,3,3,3),(7,5)),((4,4,3,3),(6,6)),((4,3,3,3,1),(6,5,1)),((3,3,3,3,2),(5,5,2)),((3,3,3,3,1,1),(5,5,1,1))}
    for p,q in pairs:
        for z in (p,q):assert tableaux(z,highest(z))==strip_count(z,highest(z))==1
    rows=[]
    for c in json.loads(ROUTE.read_bytes())['ordered_candidates']:
        s,t=c['source'],c['target']
        counts=[(tableaux(p,s),tableaux(q,t)) for p,q in pairs]
        assert counts==[(strip_count(p,s),strip_count(q,t)) for p,q in pairs]
        # All source lengths are >= the largest odd-label count.
        # Degree 14 with source length L has active slot bound 17-L.
        cap=17-max(s[2:])
        rows.append(dict(source=s,target=t,multiplicities=counts,possible=any(x and y for x,y in counts),
                         required_Ward_cap=cap,raw=c['raw_charge_orbit_size'],cartan=c['excluded_by_Cartan_certificate']))
    assert len(rows)==21 and sum(x['possible'] for x in rows)==11
    assert {tuple(x['source']) for x in rows if not x['possible'] and not x['cartan'] and x['required_Ward_cap']>10}=={(1,0,6,5,2),(2,0,6,4,2),(2,0,5,5,2)}
    return dict(source_count=len(src),pairs=pairs,rows=rows,route_sha256=hashlib.sha256(ROUTE.read_bytes()).hexdigest(),score_change=0)
if __name__=='__main__':print(json.dumps(run(),indent=2))
