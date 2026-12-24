"""SU3 target length 11: complete mixed ghost ideals in two native sectors."""
from collections import Counter, defaultdict
from itertools import combinations, product
from next_su3 import F,W,add,wt,rank_sparse,quotient,ck,mult

P=list(combinations(range(8),2))
def wedge(i,j):
    return tuple(sorted((i,j))), 1 if i<j else -1 if i>j else 0

def ranks_and_char(counts,cols,expected):
    ranks={w:rank_sparse(c,0) for w,c in cols.items()}
    for p in (1000003,1000033):
        assert ranks=={w:rank_sparse(c,p) for w,c in cols.items()}
    ambient=sum(counts.values());counts.subtract(ranks)
    assert min(counts.values())>=0
    result=(ambient,sum(ranks.values()),sum(counts.values()),len(ranks))
    assert result==expected;print(result)
    return +counts

def ghost22():
    counts=Counter(add(wt(x),wt(y)) for x,y in product(P,repeat=2))
    cols=defaultdict(list)
    for k,y in product(range(8),P):
        w=add(W[k],wt(y))
        cols[w].append({((i,j),y):v for i,j,v in F[k] if i<j})
        cols[w].append({(y,(i,j)):v for i,j,v in F[k] if i<j})
    assert sum(rank_sparse(c,0) for c in cols.values())==384
    for k,a,b in product(range(8),repeat=3):
        c=Counter()
        for i,j,v in F[k]:
            x,s=wedge(i,a);y,t=wedge(j,b)
            if s*t:c[x,y]+=s*t*v
        cols[add(add(W[k],W[a]),W[b])].append({k:v for k,v in c.items() if v})
    return ranks_and_char(counts,cols,(784,636,148,37))

def marked21():
    counts=Counter(add(add(wt(x),W[y]),W[m]) for x,y,m in product(P,range(8),range(8)))
    cols=defaultdict(list)
    for k,y,m in product(range(8),repeat=3):
        cols[add(add(W[k],W[y]),W[m])].append({((i,j),y,m):v for i,j,v in F[k] if i<j})
    assert sum(rank_sparse(c,0) for c in cols.values())==512
    for (k,l),a in product(P,range(8)):
        c=Counter()
        for x,y,v in F[k]:
            p,s=wedge(x,a)
            if s:c[p,y,l]+=s*v
        for x,y,v in F[l]:
            p,s=wedge(x,a)
            if s:c[p,y,k]-=s*v
        cols[add(add(W[k],W[l]),W[a])].append({k:v for k,v in c.items() if v})
    return ranks_and_char(counts,cols,(1792,735,1057,37))

if __name__=='__main__':
    g=ghost22();h=marked21();adj=Counter(W)
    residuals=[ck(mult(h,quotient(5,2))),ck(mult(mult(g,adj),quotient(4,2))),ck(mult(mult(g,adj),quotient(5,1)))]
    assert residuals==[202,110,80]
    assert 16141-1665-sum(residuals)==14084
    print('residuals (+-, +1, +2)',residuals,'new rank lower bound',14084,'H upper bound',392)
