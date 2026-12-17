"""Independent exact Fraction control of streamed reduced affine rows."""
from fractions import Fraction as Q
from array import array
from random import Random

def dense_rank(A):
    a=[list(row) for row in A];r=0
    for j in range(len(a[0])):
        k=next((i for i in range(r,len(a)) if a[i][j]),None)
        if k is None:continue
        a[k],a[r]=a[r],a[k];v=a[r][j];a[r]=[x/v for x in a[r]]
        for k in range(r+1,len(a)):
            v=a[k][j]
            if v:a[k]=[x-v*y for x,y in zip(a[k],a[r])]
        r+=1
    return r

def dense_mod(A,p):
    a=[list(row) for row in A];r=0
    for j in range(len(a[0])):
        k=next((i for i in range(r,len(a)) if a[i][j]),None)
        if k is None:continue
        a[k],a[r]=a[r],a[k];z=pow(a[r][j],-1,p);a[r]=[x*z%p for x in a[r]]
        for k in range(r+1,len(a)):
            v=a[k][j]
            if v:a[k]=[(x-v*y)%p for x,y in zip(a[k],a[r])]
        r+=1
    return r

def stream(rows,primes):
    mod={p:[] for p in primes};piv={}
    for rr in rows:
        for p in primes:
            if mod[p] is None:continue
            if any(v.denominator%p==0 for v in rr):mod[p]=None;continue
            mod[p].append(array('I',(v.numerator*pow(v.denominator,-1,p)%p for v in rr)))
        row={j:v for j,v in enumerate(rr) if v}
        while row:
            k=min(row);v=row[k]
            if k not in piv:piv[k]={j:t/v for j,t in row.items()};break
            for j,t in piv[k].items():
                x=row.get(j,0)-v*t
                if x:row[j]=x
                else:row.pop(j,None)
    return piv,mod

def main():
    rng=Random(20261217);rank_checks=mod_checks=residuals=bad=free_count=0
    primes=(1000003,1000033,1000037,1048571)
    for k in range(320):
        s=1+k%10;n=s+5;r=1+k%11;m=r+3
        left=[[Q(rng.randint(-8,8),rng.randint(1,7)) for _ in range(r)] for _ in range(m)]
        right=[[Q(rng.randint(-9,9),rng.randint(1,11)) for _ in range(n)] for _ in range(r)]
        rows=[[sum(a*b[j] for a,b in zip(l,right)) for j in range(n)] for l in left]
        if k%4==0:rows[-1]=[x/primes[k//4%4] for x in rows[-1]]
        piv,mods=stream(iter(rows),primes)
        assert len(piv)==dense_rank(rows);rank_checks+=1
        assert sum(j<s for j in piv)==dense_rank([row[:s] for row in rows]);rank_checks+=1
        for p,mod in mods.items():
            if mod is None:
                assert any(v.denominator%p==0 for row in rows for v in row);bad+=1;continue
            direct=[[v.numerator*pow(v.denominator,-1,p)%p for v in row] for row in rows]
            assert [list(x) for x in mod]==direct
            assert dense_mod(mod,p)==dense_mod(direct,p);mod_checks+=1
            assert dense_mod([x[:s] for x in mod],p)==dense_mod([x[:s] for x in direct],p);mod_checks+=1
        for j in range(n):
            if j in piv:continue
            v=[Q(i==j) for i in range(n)]
            for k,row in sorted(piv.items(),reverse=True):v[k]=-sum(t*v[l] for l,t in row.items() if l!=k)
            assert all(sum(a*b for a,b in zip(row,v))==0 for row in rows)
            residuals+=m;free_count+=1
    ans=(rank_checks,mod_checks,bad,free_count,residuals)
    assert ans==(640,2400,80,1550,11050)
    print(ans)
if __name__=='__main__':main()
