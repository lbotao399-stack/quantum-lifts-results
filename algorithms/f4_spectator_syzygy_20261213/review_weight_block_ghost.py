"""Independent exact signed-integer contraction-order and native weight-inventory controls."""
import random
from collections import Counter
from itertools import combinations,product

def contraction_control():
    r=random.Random(20261219);n=0
    for trial in range(384):
        a,b,c,d,k=[r.randrange(1,9) for _ in range(5)]
        A=[[r.randrange(-3,4) for j in range(b)] for i in range(a)]
        B=[[r.randrange(-3,4) for j in range(d)] for i in range(c)]
        X=[[[r.randrange(-(1<<100),1<<100) for q in range(k)] for j in range(d)] for i in range(b)]
        f=r.randrange(-(1<<70),1<<70)
        L=[[[sum(A[i][x]*X[x][y][q] for x in range(b)) for q in range(k)] for y in range(d)] for i in range(a)]
        R=[[[sum(B[j][y]*X[x][y][q] for y in range(d)) for q in range(k)] for j in range(c)] for x in range(b)]
        for i in range(a):
            for j in range(c):
                for q in range(k):
                    z=f*sum(A[i][x]*B[j][y]*X[x][y][q] for x in range(b) for y in range(d))
                    assert z==f*sum(B[j][y]*L[i][y][q] for y in range(d))==f*sum(A[i][x]*R[x][j][q] for x in range(b))
                    n+=2
    assert n==68306
    print('EXACT_CONTRACTION_ORDER_CONTROL',n)

def inventory_control():
    roots=[]
    for i in range(4):
        for a in (-2,2):
            roots.append(tuple(a if j==i else 0 for j in range(4)))
    for i,j in combinations(range(4),2):
        for a,b in product((-2,2),repeat=2):
            roots.append(tuple(a if k==i else b if k==j else 0 for k in range(4)))
    roots+=list(product((-1,1),repeat=4))
    assert len(set(roots))==48
    rho=(11,5,3,1)
    ht=lambda a:sum(x*y for x,y in zip(a,rho))
    sub=lambda a,b:tuple(x-y for x,y in zip(a,b))
    add=lambda a,b:tuple(x+y for x,y in zip(a,b))
    positive=[r for r in roots if ht(r)>0];assert len(positive)==24
    D=[Counter() for _ in range(6)];D[0][(0,0,0,0)]=1
    for w in roots+[(0,0,0,0)]*4:
        for d in range(5,0,-1):
            for a,n in D[d-1].items():D[d][add(a,w)]+=n
    assert sum(D[5].values())==2598960 and len(D[5])==6817
    for label,ng in [('0006',2),('0005',1)]:
        lam=(-2*int(label[-1]),0,0,0)
        counts={w:(n,D[5][sub(lam,w)]) for w,n in D[5].items() if D[5][sub(lam,w)]}
        order=sorted(counts,key=lambda w:(ht(w),w));uses=Counter();edges=0;peak_temp=[0,0]
        for w in order:
            for r in positive:
                v=sub(w,r)
                if v in counts:
                    uses[v]+=1;edges+=1;px,py=counts[w];nx,ny=counts[v]
                    peak_temp[0]=max(peak_temp[0],px*ny*ng);peak_temp[1]=max(peak_temp[1],nx*py*ng)
        peak=live=0
        for w in order:
            for r in positive:
                v=sub(w,r)
                if v in counts:
                    uses[v]-=1
                    if not uses[v]:live-=counts[v][0]*counts[v][1]*ng
            if uses[w]:
                live+=counts[w][0]*counts[w][1]*ng;peak=max(peak,live)
        assert live==0 and all(v==0 for v in uses.values())
        data=(sum(a*b for a,b in counts.values()),len(counts),edges,max(a*b for a,b in counts.values()),peak,*peak_temp)
        assert data=={'0006':(28496394,1103,17518,732736,34294390,6283040,1064864),
                      '0005':(173961728,1798,30327,3141520,99031364,13468900,2390116)}[label]
        print('FULL_WEIGHT_GRAPH_INVENTORY',label,*data)
if __name__=='__main__':
    contraction_control()
    inventory_control()
