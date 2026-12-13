"""Level-29 complete middle terminal length: exact disjoint bracket ideal."""
from collections import Counter,defaultdict
from itertools import product
from next_su3 import F,W,add,wt,mon,insert,rank_sparse,ck,mult,ch,prod
from review_mixed_su3 import mon as bitmon,bracket,mul,rank as dense_rank,w as bitwt

def wedge(i,a):
    if i==a:return (),0
    return tuple(sorted((i,a))),1 if i<a else -1

def ghost():
    pairs=list(__import__('itertools').combinations(range(8),2))
    full=Counter(add(wt(x),W[y]) for x,y in product(pairs,range(8)))
    cols=defaultdict(list)
    for k,b in product(range(8),repeat=2):
        cols[add(W[k],W[b])].append({((i,j),b):v for i,j,v in F[k] if i<j})
    for k,a in product(range(8),repeat=2):
        c=Counter()
        for i,j,v in F[k]:
            x,s=wedge(i,a)
            if s:c[x,j]+=s*v
        cols[add(W[k],W[a])].append({m:v for m,v in c.items() if v})
    ranks={w:rank_sparse(c,0) for w,c in cols.items()}
    assert sum(full.values())==224 and sum(ranks.values())==119
    rows=defaultdict(list);literal=defaultdict(list)
    for a,b in product(bitmon(0,2),bitmon(1,1)):rows[bitwt(a|b)].append(a|b)
    for k,b in product(range(8),bitmon(1,1)):
        c=mul(bracket(k,0,0),b)
        literal[add(W[k],bitwt(b))].append(c)
    for k,a in product(range(8),bitmon(0,1)):
        c=mul(bracket(k,0,1),a)
        literal[add(W[k],bitwt(a))].append(c)
    for p in (1000003,1000033):
        assert all(ranks.get(w,0)==dense_rank(row,literal.get(w,[]),p) for w,row in rows.items())
    full.subtract(ranks)
    assert min(full.values())>=0 and sum(full.values())==105
    return +full

def scalar():
    full=Counter(add(wt(x),W[y]) for x,y in product(mon(6),range(8)))
    cols=defaultdict(list)
    for x,k in product(mon(5),range(8)):
        cols[add(wt(x),W[k])].append({(insert(x,i),j):v for i,j,v in F[k]})
    ranks={w:rank_sparse(c,0) for w,c in cols.items()}
    for p in (1000003,1000033):assert ranks=={w:rank_sparse(c,p) for w,c in cols.items()}
    assert sum(full.values())==13728 and sum(ranks.values())==5886 and len(ranks)==127
    # Independent upper bound from the two kernel covariants X and
    # X^2-tr(X^2)I/3, with polynomial multipliers of degrees 4 and 3.
    # They are linearly independent over the rational function field
    # (evaluate a generic diagonal traceless X with distinct eigenvalues).
    upper=mult(ch(5,False),ch(1,False))
    upper.subtract(ch(4,False));upper.subtract(ch(3,False))
    assert min(upper.values())>=0 and +upper==+Counter(ranks)
    full.subtract(ranks)
    assert min(full.values())>=0 and sum(full.values())==7842
    return +full

if __name__=='__main__':
    a=ghost();b=scalar();spectator=ch(3,False)
    assert ck(prod(ch(2,True),ch(1,True),ch(6,False),ch(3,False),ch(1,False)))==6118
    residual=ck(prod(a,b,spectator))
    assert residual==938 and 6118-residual==5180
    print('Middle terminal length 13: exact factor quotient dimensions 105, 7842; full invariant dimension 6118; H upper bound 938; classical incoming rank lower bound 5180')
