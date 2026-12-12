"""Exact dual annihilation test for SO(19), p=10 through order five.

The coefficient basis and the capacity truncation are proved in FIFTH.md.
The exterior order is D_+, D_-, external +, external -, three markers each.
No old image matrix or sampled evaluation is used.
"""
from fractions import Fraction as Q
from math import factorial, comb
from collections import defaultdict
from functools import lru_cache
from itertools import product
import json


def binomial(n, k):
    if n < 0:
        return (-1)**k * comb(k-1-n, k)
    return comb(n, k)


# The cost is twice the path excess before accounting for missing singles.
# 0..8 are symmetric G, 9 is a closed S, 10 marks w, 11 is a closed
# quartic J, 20..28 are a traceless symmetric open shear.
@lru_cache(None)
def cost(x, mask):
    return 2*sum(2 if i <= 8 else 3 if i == 11 else 0 if i == 10 else 1
                 for i in x) + 3*(mask >> 6).bit_count()


@lru_cache(None)
def sign(a, b):
    return (-1)**sum((a >> (1+i)).bit_count() for i in range(12) if b >> i & 1)


def add(*args):
    out = defaultdict(int)
    for arg in args:
        for i, v in arg.items():
            out[i] += v
    return {i:v for i, v in out.items() if v}


def mul(*args):
    out = one
    for arg in args:
        if isinstance(arg, (int, Q)):
            out = {i:v*arg for i, v in out.items()}
            continue
        nex = defaultdict(int)
        for (x, m), v in out.items():
            for (y, n), w0 in arg.items():
                if (m & n) or cost(x+y, m | n) > 6:
                    continue
                nex[tuple(sorted(x+y)), m | n] += v*w0*sign(m,n)
        out = {i:v for i, v in nex.items() if v}
    return out


def var(i):
    return {((i,),0):1}


def mat(A, *others):
    for B in others:
        A = [[add(*(mul(A[i][k], B[k][j]) for k in range(3)))
              for j in range(3)] for i in range(3)]
    return A


def tr(A):
    return add(*(A[i][i] for i in range(3)))


def quad(A, b, c):
    return add(*(mul(b[i], A[i][j], c[j]) for i, j in product(range(3), repeat=2)))


one = {((),0):1}
eye = [[one if i == j else {} for i in range(3)] for j in range(3)]
G = [[var(3*min(i,j)+max(i,j)) for i in range(3)] for j in range(3)]
C = [[add(a,b) for a,b in zip(r,s)] for r,s in zip(eye,G)]
# G squared already costs eight.
inv = [[add(a,mul(-1,b)) for a,b in zip(r,s)] for r,s in zip(eye,G)]
det = add(one,tr(G))
D = [{((),1 << i):1} for i in range(12)]
Z = [add(D[i],D[6+i]) for i in range(6)]
W = quad(inv,Z,Z[3:])
eta = quad(eye,D,D[3:])
half = Q(1,2)
S,w,J = var(9),var(10),var(11)
R0 = add(mul(-half,eta),S)
R1 = add(R0,mul(half,W))
A = [[var(20+3*min(i,j)+max(i,j)) for i in range(3)] for j in range(3)]
A[2][2] = mul(-1,add(A[0][0],A[1][1]))


def entry(i,j):
    return add(mul(add(S,J),eye[i][j]),mul(add(w,R0),G[i][j]),A[i][j],
               mul(half,D[i],D[3+j]),mul(half,D[j],D[3+i]),
               mul(-half,Z[i],Z[3+j]),mul(-half,Z[j],Z[3+i]))


T = [[entry(i,j) for j in range(3)] for i in range(3)]
a = tr(mat(inv,T))
b = tr(mat(inv,T,inv,T))
e = quad(mat(inv,T,inv),Z,Z[3:])
f = quad(mat(inv,T,inv,T,inv),Z,Z[3:])


def pair(B,P):
    return add(quad(B,P,Z[3:]),quad(B,Z,P[3:]))


# P is three times the single trace of the cubic dotted tensor.
P = [add(mul(5,D[6+i]),mul(tr(G),D[i]),
         *(mul(2,G[i%3][j],D[3*(i//3)+j]) for j in range(3)))
     for i in range(6)]
L = pair(eye,P)
M = add(mul(a,L),mul(-1,pair(T,P)))
K = add(mul(45,J),mul(15,S,tr(G)),mul(6,tr(mat(A,G))),
        mul(-25,quad(eye,D[6:],D[9:])))
WW = mul(W,W)
WWW = mul(WW,W)
B2 = add(mul(WW,a),mul(-2,W,e))
# Each item gives grade t, dual weight, number of dotted pairs in the
# polynomial, use of R+W/2 in place of R, and the polynomial itself.
terms = [
    (0,-340,0,False,one),
    (2,34,0,True,one),
    (2,Q(-170,7),1,True,W),
    (2,Q(15,2),2,True,WW),
    (2,Q(-5,3),3,True,WWW),
    (2,Q(-32,3),1,False,a),
    (2,-2,3,False,B2),
    (4,Q(170,21),1,True,W),
    (4,Q(-5,2),2,True,WW),
    (4,Q(5,6),3,True,WWW),
    (4,Q(-16,9),2,True,mul(a,W)),
    (4,Q(1,4),3,True,mul(a,WW)),
    (4,Q(-5,18),4,True,mul(a,WWW)),
    (4,1,3,True,B2),
    (4,Q(-8,9),1,False,K),
    (4,Q(4,3),2,False,M),
    (4,Q(28,9),2,False,add(mul(a,a),mul(-1,b))),
    (4,Q(-14,9),3,False,add(mul(b,W),mul(-1,f))),
    (4,Q(-7,18),4,False,add(mul(b,WW),mul(-2,W,f))),
    (4,Q(4,3),3,False,mul(a,add(mul(a,W),mul(-1,e)))),
    (4,Q(10,3),0,False,mul(10,tr(G))),
    (4,Q(-5,24),3,True,mul(WW,L)),
]


def rows():
    coefficients = defaultdict(lambda: defaultdict(Q))
    for t,weight,d,shifted,polynomial in terms:
        g = mul(weight,polynomial,*([det]*(t//2)))
        degree = 10-t-d
        for j in range(degree+1):
            for (x,mask),value in mul(g,*([R1 if shifted else R0]*j)).items():
                q = degree-j+x.count(10)
                key = tuple(i for i in x if i != 10),mask,10-t-q
                coefficients[key][t] += value*Q(factorial(q),factorial(degree-j)*factorial(j))
    return coefficients


def verify():
    counts = defaultdict(int)
    nontrivial = defaultdict(int)
    for (x,mask,n),values in rows().items():
        deficit2 = cost(x,mask)+6-(mask & 63).bit_count()
        assert deficit2%2 == 0
        alpha = sum(2 if i == 11 else 1 for i in x)+(mask >> 6).bit_count()
        for s in (4,5):
            if deficit2 > 2*(10+2*s+2-19) or 10-s-n < 0:
                continue
            summands = []
            for t,v in values.items():
                multiplier = sum(2**i*binomial(19-20-t+2*alpha,i)
                                 *binomial(10-s-n,s-t-i)
                                 for i in range(s-t+1))
                summands.append(v*multiplier)
            counts[s] += 1
            nontrivial[s] += bool(any(summands))
            assert sum(summands) == 0, (x,mask,n,s,summands)
    assert nontrivial[4] and nontrivial[5]
    return dict(rows=dict(counts), cancellations=dict(nontrivial),
                terms=len(terms), endpoint="-340 * 2^10", all_zero=True)


if __name__ == "__main__":
    print(json.dumps(verify(),sort_keys=True,indent=2))

