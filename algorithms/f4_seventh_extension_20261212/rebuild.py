"""Construct integral five-ghost seeds. Exact equations are checked by exacty.cpp."""
from hashlib import sha256
from pathlib import Path
from math import prod
import json

HERE=Path(__file__).resolve().parent
RECIPES=json.loads((HERE/'lifts.json').read_text())
PRIMES=RECIPES['primes']
TYPES=RECIPES['types']

def read(p,t):
    with open('seed'+str(p)+'/'+t) as f:
        n=int(next(f))
        rows={}
        for line in f:
            a,m,*v=map(int,line.split())
            assert a in (9,17) and m.bit_count()==5 and 0<=m<(1<<52)
            assert len(v)==n and (a,m) not in rows
            rows[a,m]=v
    return n,rows

def normalize(p,n,rows,pivots=None):
    # Diagonalize the same coordinate minor for all primes.
    z={}
    keys=[]
    for k in (sorted(rows) if pivots is None else pivots):
        r=rows[k]+[int(i==len(z)) for i in range(n)]
        for i,v in sorted(z.items()):
            if r[i]:
                r=[(a-b*r[i])%p for a,b in zip(r,v)]
        if not any(r[:n]):
            continue
        j=next(j for j in range(n) if r[j])
        iv=pow(r[j],-1,p)
        vec=[b*iv%p for b in r]
        z={i:[(a-b*v[j])%p for a,b in zip(v,vec)] for i,v in z.items()}
        z[j]=vec
        keys.append(k)
        if len(z)==n:
            break
    assert len(z)==n
    inv=[[z[i][n+j] for i in range(n)] for j in range(n)]
    columns={k:tuple(sum(a*b for a,b in zip(v,w))%p for w in inv) for k,v in rows.items()}
    return keys,columns

def recover(t,recipe):
    scales=recipe['scales']
    n=len(scales)
    ps=PRIMES[:recipe['count']]
    q=prod(ps)
    assert ps[1]==1048571
    coefs=[q//p*pow(q//p,-1,p) for p in ps]
    size,rows=read(ps[1],t)
    assert size==n
    pivots,primary=normalize(ps[1],n,rows)
    data=[]
    for p in ps:
        if p==ps[1]:
            data.append(primary)
            continue
        size,rows=read(p,t)
        assert size==n
        keys,col=normalize(p,n,rows,pivots)
        assert keys==pivots
        data.append(col)
    def center(z):
        return (z+q//2)%q-q//2
    path=Path('exact')/t
    maximum=0
    with path.open('w') as f:
        print(n,file=f)
        for a,m in sorted(set().union(*data)):
            cols=[r.get((a,m),(0,)*n) for r in data]
            v=[center(s*sum(x*y for x,y in zip(coefs,z))) for s,z in zip(scales,zip(*cols))]
            maximum=max(maximum,max(map(abs,v)))
            print(a,m,*v,file=f)
    assert 2*maximum<q and maximum.bit_length()==recipe['bits']
    assert sha256(path.read_bytes()).hexdigest()==recipe['sha256'],t
    print(t,n,len(ps),maximum.bit_length(),flush=True)

if __name__=='__main__':
    for t,recipe in TYPES.items():
        recover(t,recipe)
