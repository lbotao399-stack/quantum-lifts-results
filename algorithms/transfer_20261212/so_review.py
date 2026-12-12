"""Independent characteristic-zero review. No producer functions or data are imported."""
import hashlib,itertools,math
from collections import defaultdict
from fractions import Fraction as F

def _screen(N):
    # Build the detector inventory forward from the coefficient degree.
    L=N+3
    packet=defaultdict(list)
    for s in range(2,(N+1)//6+1):
        for j in range((N+1-6*s)//4+1):
            for m in range(5):
                n=N+1-3-6*s-4*j-2-2*m
                if n<0 or n%2:continue
                w=(1+2*s+2*j+n+4+m,1+2*s+2*j+m,1+2*s)
                assert sum(w)==L
                if w[0]%2==w[1]%2==0 and w[2]%2==1 and w[2]>5 and w[0]-w[2]>18:
                    packet[w].append([m,n//2,j,s])
    weights=sorted(((L-b-c,b,c) for c in range(L//3+1)
                    for b in range(c,(L-c)//2+1)),reverse=True)
    assert set(packet)<=set(weights)
    freq=[0]*3
    dig=hashlib.sha256()
    selected=None
    for w in weights:
        rows=sorted(packet[w])
        freq[len(rows)]+=1
        line=','.join(map(str,w))+':'+''.join(','.join(map(str,r))+'/' for r in rows)
        dig.update((line+'\n').encode())
        if selected is None and len(rows)==2:selected=(w,rows)
    assert selected is not None
    return selected,dict(total=len(weights),component_histogram=freq,sha256=dig.hexdigest())

def _add(*terms):
    out=defaultdict(F)
    for factor,x in terms:
        for e,c in x.items():out[e]+=factor*c
    return {e:c for e,c in out.items() if c}

def _mul(x,y):
    out=defaultdict(F)
    for e,c in x.items():
        for f,d in y.items():out[tuple(a+b for a,b in zip(e,f))]+=c*d
    return {e:c for e,c in out.items() if c}

def _lap(x):
    out=defaultdict(F)
    for e,c in x.items():
        for i,n in enumerate(e):
            if n<2:continue
            v=list(e)
            v[i]-=2
            out[tuple(v)]+=(1 if i==0 else -1)*n*(n-1)*c
    return {e:c for e,c in out.items() if c}

def _harmonic(f,q):
    # Recover the quadratic multiple of q by solving Delta(q u)=Delta f.
    g=_lap(f)
    v=_add((F(1,14),g),(F(-1,280),_mul(q,_lap(g))))
    return _add((1,f),(-1,_mul(q,v)))

def _table():
    x,y,z=({e:F(1)} for e in ((1,0,0),(0,1,0),(0,0,1)))
    left=_add((1,x),(1,y))
    right=_add((1,x),(-1,y))
    q=_add((1,_mul(left,right)),(-1,_mul(z,z)))
    assert q=={(2,0,0):1,(0,2,0):-1,(0,0,2):-1}
    shifts=0
    for i,j in itertools.combinations_with_replacement([x,y,z],2):
        assert not _harmonic(_mul(q,_mul(i,j)),q)
        shifts+=1
    out=[]
    for alpha in sorted((e for e in itertools.product(range(4),repeat=3) if sum(e)==3),reverse=True):
        diagonal={alpha:F(1,2)}
        full=_add((1,_mul(_add((1,left),(1,diagonal)),_add((1,right),(1,diagonal)))),
                  (-1,_mul(z,z)))
        h=_harmonic({e:c for e,c in full.items() if sum(e)==4},q)
        assert not _lap(h)
        # Restriction to A+t e_2 picks the linear term. For the transverse
        # cubic, extract the coefficient of y^3-3 y z^2 modulo (y^2+z^2)y.
        one=h.get((3,1,0),F(0))/4
        three=(h.get((1,3,0),F(0))-h.get((1,1,2),F(0)))/16
        out.append((list(alpha),one,three))
    return out,shifts

def _signs(d):
    # Positive-mode identity on the ordered endpoint basis.
    def direction(i,j,n):
        return [[int((u,v)==(i,j))-(-1)**n*int((v,u)==(i,j))
                 for v in range(2)] for u in range(2)]
    for a,b,c,t,n,h in itertools.product(range(2),repeat=6):
        original=direction(a,b,n)
        x,y=direction(c,b,n+h),direction(a,c,n+h)
        for u,v in itertools.product(range(2),repeat=2):
            assert ((u==c)*original[t][v]+(-1)**h*(v==c)*original[u][t]
                    ==(t==a)*x[u][v]+(-1)**h*(t==b)*y[u][v])
    sign_cases=0
    for s in range(2*d+1):
        signs=set()
        for j in range(d+1):
            if d+j==s:continue
            signs.add((j+abs(d+j-s)-1)%2)
            sign_cases+=1
        assert len(signs)==1
    return sign_cases

def _primitive(N,w):
    assert N>26 and N%2==0 and min(w)>2*((N+2)-N)+1 and max(w)-min(w)>18
    assert all(min(w)>2*i+2*(2-i)+1 for i in range(3))
    # Cover the old degree-argument range, including every parameter substitution.
    old=[]
    for p in range((N+3)//2+1):
        r=N+3-2*p
        if r>=0 and p>=r+3 and N<p+2*r+3:
            assert p-r<6 and max(w)-min(w)>2*(p-r)
            old.append([p,r])
    assert (N+2)//2+5<=N and (N+2)//2+4<N and 2*N-8!=N+2
    return old

def _lift(N,w,certificate):
    assert certificate["incoming_orders"]==[] and certificate["first_forbidden_order"]==min(w)+1
    targets=certificate["outgoing"]
    assert len(targets)==min(w)
    higher=[]
    for k,item in enumerate(targets,1):
        mu=[n-k for n in w]
        t=mu+[k,k]
        assert min(t)>=0 and sum(t)==N+3-k and item["order"]==k
        assert item["flavour_first"]==t and item["Y"]==sum(t) and item["induced_rank"]==0
        if sum(t)%2:
            reason='odd terminal length'
        elif sum(t)//2<=N//2:
            reason='Cartan separated'
        else:
            assert k==1 and sum(t)==N+2
            # Even rows after adding two boxes to the scalar subdiagram.
            # Allow even non-horizontal additions, a stronger test.
            assert [n%2 for n in mu]==[1,1,0]
            for i,j in itertools.combinations_with_replacement(range(5),2):
                a=mu+[0,0]
                a[i]+=1
                a[j]+=1
                if a!=sorted(a,reverse=True) or any(n%2 for n in a):continue
                assert a[3:]==[0,0] and sum(a)==N+2
                higher.append(a[:3])
            assert len(higher)==1 and higher[0]==[w[0],w[1],w[2]-1]
            reason='polarized finite identity'
        assert item["proof"]==reason
    return higher

def review(N,which,certificate):
    assert type(N) is int and N%2==0 and N>26 and which in (0,1)
    c=certificate
    assert c['group']=='SO' and c['defining_dimension']==N and c['which']==which
    assert c['reflection']=='even' and c['Y']==N+2 and c['j']==2*(N+3)
    (w,rows),window=_screen(N)
    assert window==c['window'] and list(w)+[0,0]==c['flavour_first'] and [0,0]+list(w)==c['machine_order']
    assert c['detector_rows']==rows and [r[0] for r in rows]==[1,3]
    assert c['transverse_degree']==rows[which][0] and c['axial_casimir']==rows[which][0]**2
    assert rows[0][2]==rows[1][2]+1 and rows[0][1]==rows[1][1] and rows[0][3]==rows[1][3]
    source=c['source']
    assert source['recipe']=='SO.md' and source['linear_paths']==N and source['cubic_paths']==1
    assert source['minor_size']==N+1
    raw,shifts=_table()
    columns=[(alpha,[2*(-1)**rows[0][2]*one,2*(-1)**rows[1][2]*three]) for alpha,one,three in raw]
    for (u,col),(v,row) in itertools.combinations(columns,2):
        det=col[0]*row[1]-col[1]*row[0]
        if det:break
    else:raise AssertionError('no independent native probes')
    assert source['cubic_exponents']==[u,v]
    expected=list(zip(col,row))
    assert c['pairing_matrix']==[list(map(str,r)) for r in expected]
    assert str(det)==c['determinant']
    # Check the requested column on both rows, without using the producer inverse.
    vector=list(map(F,source['inverse_column']))
    assert len(vector)==2
    result=[sum(x*y for x,y in zip(vector,r)) for r in expected]
    assert result==[int(k==which) for k in range(2)]==c['paired_column']
    assert c['conclusion']=='formal all-order survival under the stated page hypotheses'
    return dict(passed=True,charges_rescreened=window['total'],independent_quartics=len(raw),
                quadratic_shifts=shifts,endpoint_modes=64,cofactor_sign_cases=_signs(N+1),
                old_degree_parameters=_primitive(N,w),first_target_even_shapes=_lift(N,w,c),
                selected_pairing=list(map(int,result)),orders_checked=min(w))
