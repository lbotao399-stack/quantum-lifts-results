"""Unspecialized orthogonal search. Calling run is reserved for the registered controller."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import comb

def _degrees(a,b,c):
    # Solve the three highest weight equations, testing every transverse
    # degree of the quartic. No charge or determinant power is prescribed.
    if a%2 or b%2 or c%2==0 or c<=5 or a-c<=18:
        return []
    out=[]
    for m in range(5):
        twice=(a-b-4,b-c-m,c-1)
        if min(twice)<0 or any(n%2 for n in twice):continue
        i,j,s=(n//2 for n in twice)
        if s>=2:out.append([m,i,j,s])
    return out

def _weights(N):
    L=N+3
    for a in range(L,(L+2)//3-1,-1):
        for b in range(min(a,L-a),(L-a+1)//2-1,-1):
            yield a,b,L-a-b

def _polarize(alpha,m):
    # The probe contributes x_1 x^alpha to the quartic part of det M.
    # Expand q^k Delta^k on this one monomial as ordered index strings.
    degree=(alpha[0]+1,alpha[1],alpha[2])
    aim=[4-m,m,0]
    value=Q(0)
    for k,c in enumerate((Q(1),Q(-1,14),Q(1,280))):
        for derivatives in product(range(3),repeat=k):
            for multipliers in product(range(3),repeat=k):
                e=list(degree)
                h=c
                for p in derivatives:
                    h*=e[p]*(e[p]-1)*(1 if p==0 else -1)
                    e[p]-=2
                for p in multipliers:
                    h*=1 if p==0 else -1
                    e[p]+=2
                if e==aim:value+=h
    return value/comb(4,m)

def _entry(alpha,component):
    m,i,j,s=component
    h=_polarize(alpha,m)
    if m==3:h-=Q(3,4)*_polarize(alpha,1)
    assert m in (1,3)
    # det C = 2, det B = q11 = 1, leading quadratic minor = -1.
    return 2*(-1)**j*h

def _pivots(components):
    assert len(components)==2
    pairs=[]
    for u in range(3,-1,-1):
        for v in range(3-u,-1,-1):
            alpha=[u,v,3-u-v]
            col=[_entry(alpha,row) for row in components]
            if not any(col):continue
            if not pairs:
                pairs.append((alpha,col))
                continue
            (first,(a,c)),=pairs
            b,d=col
            det=a*d-b*c
            if det:
                return [first,alpha],[[a,b],[c,d]],det
    return None

def _orders(N,mu):
    result=[]
    for k in range(1,min(mu)+1):
        target=[v-k for v in mu]+[k,k]
        L=N+3-k
        assert sum(target)==L and min(target)>=0
        if k==1:reason='polarized finite identity'
        elif L%2:reason='odd terminal length'
        else:
            assert L<=N
            reason='Cartan separated'
        result.append(dict(order=k,flavour_first=target,Y=L,proof=reason,induced_rank=0))
    return result

def run(N,which):
    if type(N) is not int or N<=26 or N%2 or which not in (0,1):
        raise ValueError('expected an even orthogonal defining dimension above the finite inventory and a pivot index')
    log=sha256()
    counts=[0,0,0]
    first=None
    for a,b,c in _weights(N):
        components=_degrees(a,b,c)
        counts[len(components)]+=1
        log.update(f'{a},{b},{c}:'.encode())
        for row in components:log.update(('%d,%d,%d,%d/'%tuple(row)).encode())
        log.update(b'\n')
        if len(components)==2:
            test=_pivots(components)
            if test and first is None:first=([a,b,c],components,test)
    if first is None:raise ArithmeticError('no certified joint pivot in the window')
    mu,components,(probes,matrix,det)=first
    (a,b),(c,d)=matrix
    chosen=[x/det for x in ([d,-c] if which==0 else [-b,a])]
    pairing=[sum(x*y for x,y in zip(row,chosen)) for row in matrix]
    assert pairing==[int(i==which) for i in (0,1)]
    m=components[which][0]
    for h,i,j,s in components:
        assert 3+6*s+4*j+2*i+2+2*h==N+1
    return dict(group='SO',defining_dimension=N,which=which,reflection='even',
        Y=N+2,j=2*(N+3),flavour_first=mu+[0,0],machine_order=[0,0]+mu,
        window=dict(total=sum(counts),component_histogram=counts,sha256=log.hexdigest()),
        detector_rows=components,transverse_degree=m,axial_casimir=m*m,
        source=dict(recipe='SO.md',linear_paths=N,cubic_paths=1,minor_size=N+1,
                    cubic_exponents=probes,inverse_column=list(map(str,chosen))),
        pairing_matrix=[list(map(str,row)) for row in matrix],determinant=str(det),
        paired_column=list(map(int,pairing)),incoming_orders=[],outgoing=_orders(N,mu),
        first_forbidden_order=min(mu)+1,
        conclusion='formal all-order survival under the stated page hypotheses')
