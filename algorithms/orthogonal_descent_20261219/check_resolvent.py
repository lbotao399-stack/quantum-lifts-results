"""Symbolic proof checks independent of the Fourier moments and row producer."""
import sympy as sp
from itertools import product, permutations
from math import prod, factorial, comb
from fractions import Fraction as F


def pauli():
    I = sp.I
    H,E,Fm = (sp.Matrix(a) for a in ([[1,0],[0,-1]],[[0,1],[0,0]],[[0,0],[1,0]]))
    s = H,E+Fm,-I*(E-Fm)
    e = sp.eye(2)
    M = sp.Matrix(2,2,sp.symbols('m:4'))
    tilde = M.adjugate()
    for i in range(3):
        a = sum((sp.LeviCivita(j,i,k)*s[k]*M*s[j] for j,k in product(range(3),repeat=2)),sp.zeros(2))
        b = sum((sp.LeviCivita(j,i,k)*s[k]*tilde*s[j] for j,k in product(range(3),repeat=2)),sp.zeros(2))
        assert (a-I*(sp.trace(M)*s[i]-sp.trace(s[i]*M)*e)).expand().is_zero_matrix
        assert (b-I*(s[i]*M+M*s[i])).expand().is_zero_matrix
    g = sp.Matrix([[sp.trace(x*y)/2 for x in [H,E,Fm]] for y in [H,E,Fm]])
    assert g.det()==-sp.Rational(1,4)
    transform = sp.Matrix([[-1,0,0],[0,-sp.S.Half,-sp.S.Half],[0,-I/2,I/2]])
    assert transform.det()==-1/(2*I)
    for j in range(3):
        assert sum((s[i]*transform[i,j] for i in range(3)),sp.zeros(2))==-[H,E,Fm][j]


def pair():
    u,a,b,c,z = sp.symbols('u a b c z')
    v,w = u-2*z*a,-u-2*z*a
    g,h = a*(u-z*a),-a*(u+z*a)
    def derivative(x):
        return sp.factor(sp.diff(x,u)+sp.diff(x,a)*b+sp.diff(x,b)*c)
    V,W = derivative(v),derivative(w)
    G,H = derivative(g)/V,derivative(h)/W
    # Expand the numerator and denominator up to second order separately
    # on both axes. Compute each partial derivative by formal division.
    t = sp.Symbol('t')
    def ratio(x,y,l,r):
        den = (x-y)*(x+y)+4*z*(l-r)
        num = (x-3*y)*l+(3*x-y)*r
        m = lambda p,i: sp.expand(p).coeff(t,i)
        assert not sp.cancel(m(num,0)) and not sp.cancel(m(den,0))
        q = sp.factor(m(num,1)/m(den,1))
        return q,sp.factor((m(num,2)-q*m(den,2))/m(den,1))
    P = g+t*G+t**2*derivative(G)/(2*V)
    Q = h+t*H+t**2*derivative(H)/(2*W)
    T,Tv = ratio(v+t,w,P,h)
    U,Tw = ratio(v,w+t,g,Q)
    Tvv = ratio(v+t,v,P,g)[0]
    Tww = ratio(w,w+t,h,Q)[0]
    assert T==U and not sp.cancel(T-a-2*u*b)
    assert Tvv==Tww and not sp.cancel(Tvv-a+u*b)
    twist = sp.factor((Tvv+Tww-2*T)/(w-v)+Tw-Tv)
    assert not sp.cancel(v-3*w-4*z*T-4*u*V)
    assert not sp.cancel(3*v-w+4*z*T+4*u*W)
    assert not sp.cancel(-2*z*twist/u-derivative(sp.log(-W/V)))


def independent_rows(row):
    N,p = row['N'],row['p']
    c,d = N-p-2,2*p-N
    a = (c+1)//2
    assert row['rows']==list(range(a,2*a)) and row['columns']==list(range(0,2*a,2))
    assert d in (1,2)
    # Finite differences of the paired evaluations. This uses neither
    # expansion of (1+2x)^delta nor rational matrix inversion.
    points = range(a,2*a)
    nodes = [F((2*h-c)**2,4) for h in points]
    det = prod(y-x for i,y in enumerate(nodes) for x in nodes[:i])
    det *= prod(F(2 if d==1 else 2+c-2*k,factorial(2*k)) for k in range(a))
    if c%2==0:
        det /= 2
    assert det==int(row['determinant'])>0
    weights = list(map(F,row['native_relation_weights']))
    leading = F(row['coefficient_for_unit_leading_row'])
    assert weights[-1]*leading==-F(1,4)
    for j in range(a):
        value = 0
        for i,r in enumerate(points):
            m = p-r-3
            x = sum(comb(2*r-c,r-h)*comb(d+h-1,d+2*j-1) for h in range(c-r,r+1))
            assert x==row['matrix'][i][j]
            native = F(2**m*prod(q*(q+1)*(q+2) for q in range(1,r+1)),factorial(m))
            assert weights[i]*native==F(row['combination'][i])
            value += weights[i]*native*x
        assert value==int(j==0)


if __name__=='__main__':
    pauli()
    pair()
    print('Pauli contractions and the full resolvent Jacobian agree.')
