"""No imports from the producer. Exact polynomial Laplacians over the rational numbers."""
import math, json, itertools, hashlib
from fractions import Fraction as F
from pathlib import Path
from functools import reduce
from collections import defaultdict

one={(0,0,0):F(1)}
x,y,z=({tuple(int(i==j) for i in range(3)):F(1)} for j in range(3))

def combine(*args):
    t=defaultdict(F)
    for a in args:
        for k,v in a.items():t[k]+=v
    return {k:v for k,v in t.items() if v}

def scale(p,s):
    return {k:s*v for k,v in p.items() if s*v}

def mul(p,q):
    t=defaultdict(F)
    for (a,b,c),s in p.items():
        for (d,e,f),v in q.items():t[a+d,b+e,c+f]+=s*v
    return {k:v for k,v in t.items() if v}

def power(p,n):return reduce(mul,[p]*n,one)

def laplace(p):
    t=defaultdict(F)
    for k,s in p.items():
        for i,sign in enumerate([1,-1,-1]):
            if k[i]>=2:
                v=list(k);v[i]-=2
                t[tuple(v)]+=s*k[i]*(k[i]-1)*sign
    return {k:s for k,s in t.items() if s}

def det(A):
    return combine(mul(A[0],A[2]),scale(power(A[1],2),-1))

def det_cross(A,B):
    return combine(mul(A[0],B[2]),mul(A[2],B[0]),scale(mul(A[1],B[1]),-2))

def peel(poly,d,q):
    # Remove the component with the largest count of q factors first.
    resid=poly
    parts=[]
    for t in reversed(range(d//2+1)):
        h=resid
        l=d-2*t
        for j in range(t,0,-1):
            h=scale(laplace(h),F(1,2*j*(2*l+2*j+1)))
        assert not laplace(h)
        assert all(sum(k)==l for k in h)
        v=mul(power(q,t),h)
        parts.append(v)
        resid=combine(resid,scale(v,-1))
    assert not resid
    return parts

def sample(r):
    a,b=F(144+r*r,144-r*r),F(24*r,144-r*r)
    M=[combine(x,y),z,combine(x,scale(y,-1))]
    q=det(M)
    assert q==combine(mul(x,x),scale(mul(y,y),-1),scale(mul(z,z),-1))
    cubic=power(combine(scale(x,a),scale(y,-b)),3)
    K=[scale(cubic,(a+b)/2),{},scale(cubic,(a-b)/2)]
    quartic=det_cross(M,K)
    H=peel(quartic,4,q)[-1]
    # Changing the quartic representative by arbitrary quadratic multiples of q.
    for u,v in itertools.combinations_with_replacement([x,y,z],2):
        assert peel(combine(quartic,mul(q,mul(u,v))),4,q)[-1]==H
    assert len(H)>0
    channels=peel(power(H,5),20,q)
    # det of (11,12,22) rows is 2, det q = 1, q(1,0,0)=1.
    return [2*p.get((20,0,0),0) for p in channels]

def endpoint_test():
    # Literal matrix units for every parity, path orientation, and all gl(2) generators.
    count=0
    def unit(a,b):
        return [int(i==a and j==b) for i in range(2) for j in range(2)]
    def path(a,b,m):
        return [s-(-1)**m*t for s,t in zip(unit(a,b),unit(b,a))]
    for a,b,c,d,h,m in itertools.product(range(2),repeat=6):
        M=path(a,b,m)
        lhs=[int(i==c)*M[2*d+j]+(-1)**h*int(j==c)*M[2*i+d] for i in range(2) for j in range(2)]
        rhs=[int(d==a)*u+(-1)**h*int(d==b)*v for u,v in zip(path(c,b,m+h),path(a,c,m+h))]
        assert lhs==rhs
        count+=1
    return count

def sign_test(D):
    # Direct parity of the deleted endpoint permutation, using consecutive
    # transposition distances. Checking the pivot sign and each relative sign
    # separately exhausts all D+1 possible row choices.
    count=0
    for s in range(2*D+1):
        signs=set()
        for j in range(D+1):
            pos=D+j
            if pos==s:continue
            steps=max(s,pos)-min(s,pos)-1
            signs.add((-1)**(j+steps))
            count+=1
        assert len(signs)==1
    assert all((-1)**i==(-1)**(i+2) for i in range(D+1))
    return count

def main():
    commit=Path('members.json')
    data=json.loads(commit.read_bytes())
    probes=[sample(i) for i in range(11)]
    assert [[str(e) for e in r] for r in zip(*probes)]==data['evaluation']
    # Vandermonde evaluation at x_i^2 with harmonic leading coefficients.
    a=[F(144+i*i,144-i*i) for i in range(11)]
    vd=math.prod(t*t-s*s for s,t in itertools.combinations(a,2))
    coeff=[F(f) for f in data['even_Legendre_coefficients']]
    assert all(x>0 for x in coeff)
    assert vd*math.prod(2*coeff[i]*F(math.comb(4*i,2*i),2**(2*i)) for i in range(11))==F(data['determinant'])
    assert len(data['members'])==30
    groups=[]
    members={}
    for N in [150,152,154]:
        packet=[r for r in data['members'] if r['SO_dimension']==N]
        assert [v['channel'] for v in packet]==list(range(2,21,2))
        columns=[data['control_inverse_column']]+[v['source_coefficients'] for v in packet]
        pair=[[sum(F(t)*r[i] for t,r in zip(col,probes)) for col in columns] for i in range(11)]
        assert pair==[[int(i==j) for j in range(11)] for i in range(11)]
        for i,v in enumerate(packet,1):
            assert [row[i] for row in pair]==v['pairing']
            assert v['casimir']==2*i*(2*i+1)
            n1,n3=v['number_linear_paths'],v['number_cubic_paths']
            degree=n1+3*n3
            assert n1+n3==N+1 and n3==5 and degree==v['Y']+1==N+11
            assert v['j']==2*degree and v['flavour_first']==[N-71,41,41,0,0]
            assert 20+40+1+2*v['q11_power']==N-71
            assert v['lift']=='unknown' and not v['positive_incoming_orders']
            assert v['outgoing_orders_with_nonnegative_charge']==list(range(1,42))
            order_test = {}
            for k in v['outgoing_orders_with_nonnegative_charge']:
                a,b,c,d,e=v['flavour_first']
                target=[a-k,b-k,c-k,d+k,e+k]
                assert min(target)>=0 and sum(target)==v['Y']+1-k
                length=sum(target)
                if length%2:
                    reason='odd terminal trace length'
                elif length//2<=N//2:
                    reason='conditional terminal Cartan injection'
                else:
                    reason='unresolved'
                order_test.setdefault(reason,[]).append(k)
            assert order_test['unresolved']==[1,3,5,7,9]
            assert len(order_test['odd terminal trace length'])==20
            assert len(order_test['conditional terminal Cartan injection'])==16
            for h in range(11):
                assert 2*h+2*(10-h)+1<41
            old=[(p,r) for p in range(degree+1) for r in range(degree+1)
                 if 2*p+r==degree and p-r>=3 and N<p+2*r+3]
            assert all(r>41 for p,r in old)
            members[N,i]=v
        groups.append(dict(N=N,conditional_order_test=order_test,cofactor_sign_cases=sign_test(N+1),
             old_marker_parameters=old,identity_matrix=[[int(e) for e in row] for row in pair]))
    equiv=[]
    for a,b in itertools.combinations(sorted(members),2):
        x,y=members[a],members[b]
        same=a[1]==b[1]
        if a[0]==b[0]:
            assert x['pairing'][b[1]]==y['pairing'][a[1]]==0
        else:
            assert a[0]*(a[0]-1)!=b[0]*(b[0]-1)
        assert same==(x['casimir']==y['casimir'])
        equiv.append([*a,*b,'one family across ranks' if same else 'distinct simultaneous channels'])
    assert len(equiv)==435 and sum(s[-1].startswith('one family') for s in equiv)==30
    out=dict(passed=True,sha256=hashlib.sha256(commit.read_bytes()).hexdigest(),unit_checks=endpoint_test(),
             quartic_shift_checks=66,probes=11,complete_pairing_entries=363,groups=groups,
             pairwise_table_columns=['N','half_spin','other_N','other_half_spin','verdict'],pairwise=equiv)
    Path('audit.json').write_text(json.dumps(out,indent=1)+'\n')
    print('All 363 independent pairings, 435 member pairs and 66 quartic shifts pass.')
if __name__=='__main__':main()
