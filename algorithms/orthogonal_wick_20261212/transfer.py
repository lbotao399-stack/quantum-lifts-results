"""Exact triangular propagation, independently from subsets and binomials."""
from fractions import Fraction as Q
from math import factorial as fact, comb, prod
import json


def choose(n,k):
    return comb(n,k) if n >= 0 else (-1)**k*comb(k-1-n,k)


def multiplier(N,p,s,t):
    k = s-t
    q = p-s-3
    assert q >= 0 and k >= 0 and t%2 == 0
    # Count the exponential terms with c first-type dimers, b second-type
    # dimers and e trimers. Keep ordinary falling derivative coefficients.
    terms = Q()
    alpha = Q(N-2*p-t,2)
    for e in range(k//2+1):
        for b in range(k-2*e+1):
            c = k-2*e-b
            terms += Q((-8)**k,4**(k+b+e)*fact(b)*fact(c)*fact(e)) * (
                prod(alpha-i for i in range(c+e))*
                prod(q+k-i for i in range(k+b)))
    # Recompute using the one-variable coefficient.
    series = sum(2**i*choose(N-2*p-t,i)*choose(q,k-i) for i in range(k+1))
    assert terms == Q(-1,2)**k * series * Q(fact(q+k),fact(q))
    return terms * prod(fact(s+i)//fact(t+i) for i in range(3))


def combine(N,p,entries):
    total = {}
    for s,c in entries.items():
        assert p+2*s+3 > N
        for t in range(0,s+1,2):
            total[t] = total.get(t,Q()) + c*multiplier(N,p,s,t)
    return {t:v for t,v in total.items() if v}


def main():
    assert multiplier(19,10,5,4) == 2520
    probe = combine(19,10,{5:1,4:-2520})
    assert max(probe) == 2 and probe[2] == -385560000
    checks = [
        (11,6,{3:1,2:-180},-25920),
        (19,10,{7:1,6:-3528,5:Q(93647232,17),4:Q(-45555229440,17)},
         Q(-11614343086080000,17)),
        (25,13,{9:1,8:-16830,7:Q(3591442800,31),6:Q(-10253747750400,31),
                5:Q(9147463857100800,31)},Q(37254166882910208000000,31)),
        (26,14,{9:1,8:-26730,7:260243280,6:-987222297600,5:1126028339251200},
         1229387507136036864000000)]
    out = []
    for N,p,series,value in checks:
        survivors = combine(N,p,series)
        assert survivors == {0:value}
        p0 = Q(12*comb(p,3)*4**(p-3),2**p*fact(p))
        assert p0 == Q(2**(p-5),fact(p-3))
        out.append(dict(N=N,p=p,order=max(series),
                        ordered_P0=str(value),pure_power=str(p0*value)))
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__ == "__main__":
    main()

