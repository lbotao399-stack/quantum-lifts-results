"""Prospectively fixed Legendre decomposition and exact interpolation of the source circuits."""
from fractions import Fraction as Q
from pathlib import Path
import json,math

def add(x,y):
    return [a+b for a,b in zip(x+[0]*max(0,len(y)-len(x)),y+[0]*max(0,len(x)-len(y)))]
def mul(x,y):
    v=[Q(0)]*(len(x)+len(y)-1)
    for i,a in enumerate(x):
        for j,b in enumerate(y):v[i+j]+=a*b
    return v
def value(p,x):return sum(a*x**i for i,a in enumerate(p))

def basis():
    b=[[Q(1)],[Q(0),Q(1)]]
    for n in range(1,20):
        b.append(add(mul([0,Q(2*n+1,n+1)],b[n]),mul([Q(-n,n+1)],b[n-1])))
    return b

def inverse(a):
    n=len(a)
    b=[r+[Q(i==j) for j in range(n)] for i,r in enumerate(a)]
    d=1
    for i in range(n):
        j=next(k for k in range(i,n) if b[k][i])
        b[i],b[j]=b[j],b[i]
        t=b[i][i]
        d*=t if i==j else -t
        b[i]=[x/t for x in b[i]]
        for j in range(n):
            if j!=i:
                b[j]=[x-b[j][i]*y for x,y in zip(b[j],b[i])]
    return d,[r[n:] for r in b]

def work():
    pol=basis()
    monic=mul([1/pol[4][4]],pol[4])
    power=[Q(1)]
    for _ in range(5):power=mul(power,monic)
    coeff=[]
    for l in range(20,-1,-2):
        v=power[l]/pol[l][l]
        assert v
        power=add(power,mul([-v],pol[l]))
        coeff.insert(0,v)
    assert not any(power)
    axes=[]
    for i in range(11):
        t=Q(i,12)
        axes.append(((1+t*t)/(1-t*t),2*t/(1-t*t),Q(0)))
    assert all(x*x-y*y==1 for x,y,z in axes)
    # Rows are normalized polar functionals on marked identities, columns are axis probes.
    a=[[2*c*value(pol[2*i],x) for x,y,z in axes] for i,c in enumerate(coeff)]
    det,inv=inverse(a)
    assert det
    for j in range(11):
        for k in range(11):
            assert sum(a[j][i]*inv[i][k] for i in range(11))==int(j==k)
    members=[]
    for N in [150,152,154]:
        p=(N-132)//2
        # Orientation, determinant of q to power 20, first-axis q powers, five quartic factors
        native=[1+40+2*p+20,1+40,1+40,0,0]
        assert sum(native)==N+11 and 3+120+2*p+10==N+1
        for l in range(2,21,2):
            members.append(dict(SO_dimension=N,flavour_first=native,Y=N+10,
                j=2*(N+11),q11_power=p,channel=l,casimir=l*(l+1),
                number_linear_paths=N-4,number_cubic_paths=5,
                source_coefficients=[str(row[l//2]) for row in inv],
                # [unit vector in full dual, including control]
                pairing=[int(i==l//2) for i in range(11)],
                positive_incoming_orders=[],outgoing_orders_with_nonnegative_charge=list(range(1,min(native[:3])+1)),
                lift='unknown'))
    return dict(axes=[[str(v) for v in row] for row in axes],
        even_Legendre_coefficients=[str(x) for x in coeff],
        evaluation=[[str(x) for x in r] for r in a],determinant=str(det),
        control_inverse_column=[str(r[0]) for r in inv],members=members)

if __name__=='__main__':
    result=work()
    Path('members.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['even_Legendre_coefficients'])
    print(len(result['members']),'members, determinant',result['determinant'])
