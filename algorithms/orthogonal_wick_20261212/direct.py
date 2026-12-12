"""Direct finite Pfaffian expansion of the two- and three-plane components.

This check never invokes the Ward equations, solves a transfer matrix,
or uses the trace-log differential. It expands matchings of the actual
skew matrix with independent labels for the selected root derivatives.
Odd masks encode the colour entries, then two external odd markers.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from functools import lru_cache
import json


def add(*args):
    r = {}
    for g in args:
        for i,c in g.items():
            r[i] = r.get(i,0)+c
    return {i:c for i,c in r.items() if c}


@lru_cache(None)
def sign(a,b):
    return (-1)**sum((a >> (i+1)).bit_count() for i in range(8) if b >> i & 1)


def mul(*args):
    r = {0:1}
    for g in args:
        if isinstance(g,(int,Q)):
            r = {i:c*g for i,c in r.items() if c*g}
            continue
        nex = {}
        for a,u in r.items():
            for b,v in g.items():
                if not a&b:
                    nex[a|b] = nex.get(a|b,0)+u*v*sign(a & 255,b & 255)
        r = {i:c for i,c in nex.items() if c}
    return r


def variable(i):
    return {1 << i:1}


def aux(row,i,j):
    return ((row[0],row[1]),(row[2],-row[0]))[i][j]


def pf(matrix):
    # Expand along the first remaining row, using no determinant divisions.
    @lru_cache(None)
    def visit(indices):
        if not indices:
            return {0:1}
        first = indices[0]
        return add(*(mul((-1)**(i-1),matrix[first][j],
                          visit(indices[1:i]+indices[i+1:]))
                     for i,j in enumerate(indices) if i and matrix[first][j]))
    return visit(tuple(range(len(matrix))))


# Deterministic generic entries, no exceptional wall or orthonormal frame.
M = ((2,1,-2),(-1,3,4),(1,2,5))
B,C = ((1,-2,3),(2,4,1))
x,y,z = (3,7,11),(-1,6,2),(4,-5,8)
u,v = [variable(i) for i in range(3)],[variable(i+3) for i in range(3)]
b = [mul(u[i],v[i]) for i in range(3)]
m1,m2 = variable(6),variable(7)
a,w = 3,-5
planes = list(range(3))
delta = sum(M[0][i]*(M[1][(i+1)%3]*M[2][(i+2)%3]
                    -M[1][(i+2)%3]*M[2][(i+1)%3]) for i in range(3))
assert delta
D = -8*delta


def entry(r,s,i):
    return add({0:sum(coord[i]*aux(row,r,s)
                      for coord,row in zip((x,y,z),M))},
               mul(aux(B,r,s),m1,u[i]),mul(aux(C,r,s),m2,v[i]))


def single(i):
    return add({0:a*a},mul(2*a*w,b[i]),
               mul(-1,entry(0,0,i),entry(0,0,i)),
               mul(-1,entry(0,1,i),entry(1,0,i)))


def pair(i,j):
    return mul(D,add(mul(a,b[i]),mul(a,b[j]),mul(w,b[i],b[j])))


def compute(n):
    dim = 4*n
    ref = [[{} for _ in range(dim)] for _ in range(dim)]
    skew = [[{} for _ in range(dim)] for _ in range(dim)]
    # Colour rows 2i,2i+1 are opposite null directions, followed by the
    # auxiliary index. Left multiply by the tensor colour metric times J.
    for row in range(dim):
        colour,r = divmod(row,2)
        c0,i = colour^1,r^1
        sgn = (-1)**r
        ref[row][2*c0+i] = {0:sgn}
        for j in range(2):
            g = add({0:a},mul(w,b[c0//2])) if i == j else {}
            skew[row][2*c0+j] = mul(sgn,add(g,mul((-1)**(c0%2),entry(i,j,c0//2))))
    normal = pf(ref)[0]
    assert abs(normal) == 1
    # Each oriented root is represented by the colour matrix units
    # e_ij - e_{-j,-i}. Include both orientations and both relative signs.
    roots = []
    for i,j in combinations(range(n),2):
        for eps in (0,1):
            roots.extend(((2*i,2*j+eps),(2*j+eps,2*i)))
    def covariance(i,j):
        def diff(vals):
            return add(mul((-1)**(i%2),vals[i//2]),mul(-(-1)**(j%2),vals[j//2]))
        den = (-1)**(i%2)*x[i//2]-(-1)**(j%2)*x[j//2]
        return mul(Q(-2,den),diff(u),diff(v))
    sums = []
    sizes = []
    for k in range(n+1):
        total = {}
        count = 0
        for chosen in combinations(roots,k):
            weight = mul(*(covariance(i,j) for i,j in chosen))
            if not weight:
                continue
            count += 1
            mat = [row.copy() for row in skew]
            for h,(i,j) in enumerate(chosen):
                for direction,(p,q) in enumerate(((i,j),(j,i))):
                    mark = variable(8+2*h+direction)
                    for c,d,t in ((p,q,1),(q^1,p^1,-1)):
                        for r,s in product(range(2),repeat=2):
                            row,col = 2*(c^1)+r,2*d+s
                            z0 = t*(-1)**r*aux(M[1+direction],1^r,s)
                            mat[row][col] = add(mat[row][col],mul(z0,mark))
            assert all(not add(mat[i][j],mat[j][i])
                       for i in range(dim) for j in range(i+1))
            high = (1 << (2*k))-1
            coeff = {m & 255:c for m,c in pf(mat).items() if m >> 8 == high}
            total = add(total,mul(normal,weight,coeff))
        sizes.append(count)
        sums.append(total)
    expected = [mul(*(single(i) for i in range(n))),
                add(*(mul(pair(i,j),*(single(k) for k in range(n) if k not in (i,j)))
                      for i,j in combinations(range(n),2)))]
    if n == 3:
        expected.append(mul(Q(D**2,2),add(*(mul(b[i],b[j])
                                        for i,j in combinations(range(3),2)))))
    expected.append({})
    assert sums == expected, (sums,expected)
    return dict(planes=n,nonzero_covariance_sets=sizes,
                checked_exterior_terms=[len(s) for s in sums])


if __name__ == "__main__":
    print(json.dumps([compute(2),compute(3)],indent=2,sort_keys=True))

