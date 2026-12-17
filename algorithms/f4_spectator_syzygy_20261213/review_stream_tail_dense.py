"""Independent Fraction/dense reference control of streamed native Ward elimination.
The implementation under test is ward_stream_tail; this script uses dense
rational rank and checks *every* reconstructed free-coordinate unit vector.
"""
from fractions import Fraction as Q
from random import Random
import ward_stream_tail as trial

def dense_rank(rows,n):
    a=[[Q(r.get(j,0)) for j in range(n)] for r in rows];s=0
    for j in range(n):
        i=next((i for i in range(s,len(a)) if a[i][j]),None)
        if i is None:continue
        a[s],a[i]=a[i],a[s];u=a[s][j];a[s]=[v/u for v in a[s]]
        for i in range(s+1,len(a)):
            if a[i][j]:
                u=a[i][j];a[i]=[x-u*y for x,y in zip(a[i],a[s])]
        s+=1
    return s

def run():
    rng=Random(17122026);cases=checks=kernels=0
    for n in range(2,25):
        for t in range(12):
            m=rng.randrange(1,2*n+1);width=rng.randrange(1,min(8,n)+1)
            rows=[{j:rng.randint(-4,4) for j in rng.sample(range(n),width)} for _ in range(m)]
            for r in rows[:m//4]:rows.append({j:Q(2,3)*v for j,v in r.items()})
            ref=dense_rank(rows,n)
            for cut in (0,n//3,2*n//3,n+1):
                piv=trial.eliminate(rows,cut);assert len(piv)==ref;cases+=1
                free=[j for j in range(n) if j not in piv]
                for j in free:
                    v={k:Q(k==j) for k in free}
                    for k,r in reversed(list(piv.items())):
                        assert k not in v and r[k]==1
                        v[k]=-sum(Q(str(x))*v[l] for l,x in r.items() if l!=k)
                    assert len(v)==n
                    for r in rows:
                        assert sum(x*v[l] for l,x in r.items())==0;checks+=1
                    kernels+=1
    assert (cases,kernels,checks)==(1104,3832,39028)
    print(dict(rank_comparisons=cases,complete_kernel_vectors=kernels,exact_original_row_residuals=checks))

if __name__=='__main__':run()
