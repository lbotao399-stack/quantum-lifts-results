"""Exact elimination of whole trace columns. Each R keeps native factorials."""
from fractions import Fraction as F
from math import comb, factorial


def norm(r):
    return factorial(r)*factorial(r+1)*factorial(r+2)//2


def scale(p,r):
    m = p-r-3
    assert m>=0
    return F(factorial(m),2**m*norm(r))


def entries(N,p,r,columns):
    delta,m = p+2*r+2-N,p-r-3
    assert min(delta,m)>=0
    return [sum(2**j*comb(delta,j)*comb(m,r-s-j) for j in range(min(r-s,delta)+1))
            for s in columns]


def reduce_rows(A):
    n = len(A)
    # Keep all operations on rows, including the native coefficients.
    B = [list(map(F,row))+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    det = 1
    for k in range(n):
        i = next(i for i in range(k,n) if B[i][k])
        B[k],B[i] = B[i],B[k]
        v = B[k][k]
        det *= v*(-1 if i!=k else 1)
        B[k] = [x/v for x in B[k]]
        for i in range(n):
            if i!=k and B[i][k]:
                B[i] = [x-B[i][k]*y for x,y in zip(B[i],B[k])]
    assert det.denominator==1
    return int(det),[row[n:] for row in B]


def result(N,p):
    a = (N-p-1)//2
    order = 2*a-1
    rows = range(a,order+1)
    cols = range(0,order,2)
    A = [entries(N,p,r,cols) for r in rows]
    det,inv = reduce_rows(A)
    native = [c*scale(p,r) for c,r in zip(inv[0],rows)]
    for s in range(a):
        assert sum(c*A[i][s] for i,c in enumerate(inv[0]))==int(s==0)
    return dict(N=N,p=p,first_grade=a,order_bound=order,rows=list(rows),columns=list(cols),
                matrix=A,determinant=str(det),combination=list(map(str,inv[0])),
                native_relation_weights=list(map(str,native)),
                coefficient_for_unit_leading_row=str(-1/(4*native[-1])))


if __name__=='__main__':
    import json,sys
    N = int(sys.argv[1])
    print(json.dumps(result(N,N//2+1),indent=2))
