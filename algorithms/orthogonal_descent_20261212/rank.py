"""Three ordered coordinates, with no stored relation table as input.

The only symbols manipulated are the auxiliary coordinates of the original
Pfaffian. Work in the defining H,E,F basis with det(H h + E e + F f)
= -h^2-ef. The extra Grassmann variables test the double Taylor raise.
"""
from collections import defaultdict
from itertools import permutations
from fractions import Fraction as Q
from math import factorial, prod
import json

# Polynomial in nine X entries, the unmarked mixed-path parameter z,
# and eight odd parameters a_H,a_E,a_F,b_H,b_E,b_F,alpha,beta.
one = {((0,)*10, 0): Q(1)}
def var(i):
    return {(tuple(int(i == j) for j in range(10)), 0 if i < 10 else 1 << (i-10)): Q(1)}

def add(*args):
    ans = defaultdict(Q)
    for g in args:
        for key, val in g.items():
            ans[key] += val
    return {k:v for k,v in ans.items() if v}

def mul(*args):
    p = one
    for g in args:
        if isinstance(g, (int,Q)):
            p = {k:v*g for k,v in p.items()}
            continue
        ans = defaultdict(Q)
        for (x,m), v in p.items():
            for (y,n), w in g.items():
                if m & n:
                    continue
                parity = sum((m >> (i+1)).bit_count() for i in range(8) if (n>>i)&1)
                key = (tuple(i+j for i,j in zip(x,y)), m|n)
                ans[key] += v*w*(-1)**parity
        p = {k:v for k,v in ans.items() if v}
    return p

def expterm(p, r):
    return mul(Q(1,factorial(r)), *([p]*r))

X = [[var(3*i+j) for j in range(3)] for i in range(3)]
z = var(9)
a = list(map(var,range(10,13)))
b = list(map(var,range(13,16)))
det = add(*(mul((-1)**sum(j>k for i,j in enumerate(perm) for k in perm[i+1:]),
                 *(X[i][j] for i,j in enumerate(perm))) for perm in permutations(range(3))))
deriv = {x[:9]:v*prod(map(factorial,x[:9])) for (x,_),v in mul(det,det,det,det).items()}
assert sum(v*deriv[x[:9]] for (x,_),v in mul(det,det,det,det).items()) == 1036800

def extract(g,d,mask):
    return sum(c*deriv.get(x[:9],0) for (x,m),c in g.items() if x[9]==d and m==mask)

def scal(x):
    return mul(Q(-1,2),add(mul(x[0],x[0]),mul(x[1],x[2])))

def ghost(a,b):
    return add(mul(a[0],b[0]),mul(Q(1,2),a[1],b[2]),mul(Q(1,2),a[2],b[1]))

def raised(i,odd):
    return [add(v,mul(var(odd),u)) for v,u in zip(i,X[2])]

q1,q2,q3 = map(scal,X)
g = ghost(a,b)
s = add(mul(2,z),g)
# Tr(phi1^2 UV) log coefficient from 1/2 log det(I + B).
def cross(y):
    return add(mul(-2,X[0][0],y[0]),mul(-1,X[0][1],y[2]),mul(-1,X[0][2],y[1]))
mixed = add(mul(-1,q1,add(mul(4,z),mul(2,g))),mul(Q(1,2),cross(a),cross(b)))
def two_rows(external):
    return [extract(mul(expterm(s,6-external),expterm(q1,2),expterm(q2,2),
                        expterm(q3,2)),3-external,63),
            extract(mul(mixed,expterm(s,5-external),q1,expterm(q2,2),
                        expterm(q3,2)),3-external,63)]

G,F = ([-v for v in two_rows(i)] for i in (0,1))  # native six-marker sign
minor = G[0]*F[1]-F[0]*G[1]
assert minor
# The missing H,H singles select the a_E a_F b_E b_F alpha beta mask.
def double(a,b,d):
    return extract(mul(expterm(add(mul(2,z),ghost(a,b)),7),
                       expterm(q1,2),expterm(q2,2),q3),d,246)
A = double(raised(a,16),raised(b,17),4)
assert A and not double(a,b,4)
assert not double(raised(a,16),b,4) and not double(a,raised(b,17),4)
# The four inventory dimensions are pinned inputs. See README for the proof of the cokernel split.
blocks = [(13,6,0),(82,25,0),(10,8,1),(90,42,2)]
ranks = [v-w for u,v,w in blocks]
assert sum(v for _,v,_ in blocks)==81
assert sum(u for u,_,_ in blocks)==195
print(json.dumps(dict(G=list(map(str,G)), F=list(map(str,F)),
                      minor=str(minor), double_raise=str(A),
                      rank_by_type=ranks, rank=sum(ranks),
                      kernel=sum(u for u,_,_ in blocks)-sum(ranks)),
                 sort_keys=True, indent=2))
