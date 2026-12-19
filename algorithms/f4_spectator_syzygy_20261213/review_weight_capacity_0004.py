"""Independent exact five-exterior weight capacity audit, no selected cochains."""
from collections import Counter
from itertools import combinations,product
from math import comb

def main():
    roots=[]
    for i in range(4):
        for a in (-2,2):
            roots.append(tuple(a if j==i else 0 for j in range(4)))
    for i,j in combinations(range(4),2):
        for a,b in product((-2,2),repeat=2):
            roots.append(tuple(a if k==i else b if k==j else 0 for k in range(4)))
    roots+=list(product((-1,1),repeat=4))
    assert len(set(roots))==48
    roots += [(0,0,0,0)]*4
    dp=[Counter() for _ in range(6)];dp[0][(0,0,0,0)]=1
    for w in roots:
        for d in range(5,0,-1):
            for v,c in dp[d-1].items():
                dp[d][tuple(x+y for x,y in zip(v,w))]+=c
    literal=Counter(tuple(map(sum,zip(*words))) for words in combinations(roots,5))
    assert literal==dp[5]
    assert len(literal)==6817 and sum(literal.values())==comb(52,5)==2598960
    def eu(s):
        a,b,c,d=map(int,s)
        return (2*d+2*a+4*b+3*c,2*a+2*b+c,2*b+c,c)
    expected={'0004':(714245234,13468900),'0005':(173961728,3141520),'0006':(28496394,732736),'0013':(327873254,5673820),'0022':(106587902,2390116)}
    for s,answer in expected.items():
        pairs=[c*literal[tuple(-x-y for x,y in zip(eu(s),v))] for v,c in literal.items()]
        assert (sum(pairs),max(pairs))==answer
        print(s,*answer,flush=True)
    print('FULL_WEIGHT_INVENTORY_OK',len(literal),sum(literal.values()),flush=True)

if __name__=='__main__':main()
