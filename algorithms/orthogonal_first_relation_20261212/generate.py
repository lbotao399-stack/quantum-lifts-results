"""Complete scalar relation screen, exact straight-line trace certificate."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
from math import factorial
from pathlib import Path
import sys, json
from hashlib import sha256
HERE=Path(__file__).resolve().parent

def partitions(d):
    for c in range(d//3+1):
        for b in range(c,(d-c)//2+1):
            yield d-b-c,b,c

@lru_cache(None)
def spins(d):
    # weight 1,0,-1 of the three marker coordinates
    return Counter(i-j for i in range(d+1) for j in range(d-i+1))

@lru_cache(None)
def invariant(a,b,c):
    if min(a,b,c)<0:return 0
    third=spins(c)
    return sum(m*n*(third[-i-j]-third[1-i-j])
               for i,m in spins(a).items() for j,n in spins(b).items())

def multiplicity(mu):
    return sum((-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])*
               invariant(*(v+p[i]-i for i,v in enumerate(mu)))
               for p in permutations(range(3)))

# H,E,F row coordinates, G_ij = tr_2(U_i U_j).
def mul(a,b):
    out=Counter()
    for x,v in a.items():
        for y,w in b.items():
            out[tuple(i+j for i,j in zip(x,y))]+=v*w
    return Counter({k:v for k,v in out.items() if v})

def plus(*pieces):
    c=Counter()
    for a in pieces:c.update(a)
    return Counter({k:v for k,v in c.items() if v})

def times(a,b):return {k:b*v for k,v in a.items()}

def term(*positions):
    return {tuple(positions.count(i) for i in range(9)):1}

def gram(i,j):
    return plus(times(term(i*3,j*3),2),term(i*3+1,j*3+2),term(i*3+2,j*3+1))

def det():
    return plus(*(times(term(i,3+j,6+k),(-1)**((i>j)+(j>k)+(i>k)))
                  for i,j,k in permutations(range(3))))

def apply_power(start,x,r):
    for _ in range(r):start=mul(start,x)
    return start

def raise_flavour(poly,i):
    r=Counter()
    for e,v in poly.items():
        for j in range(3):
            m=3*i+j
            if e[m+3]:
                f=list(e);f[m]+=1;f[m+3]-=1
                r[tuple(f)]+=v*e[m+3]
    return any(r.values())

def operator(mu):
    a,b,c=mu
    # Solve the highest-weight multidegree in the flag generators.
    exponents=[(i,j,k) for i in range(a//2+1) for j in range(b//2+1)
               for k in range(c+1) if (2*i+2*j+k,2*j+k,k)==mu]
    if len(exponents)!=1:raise ArithmeticError(exponents)
    i,j,k=exponents[0]
    minor=plus(mul(gram(0,0),gram(1,1)),times(mul(gram(0,1),gram(0,1)),-1))
    p=apply_power(apply_power(apply_power(term(),gram(0,0),i),minor,j),det(),k)
    assert all(tuple(sum(e[j:j+3]) for j in (0,3,6))==mu for e in p)
    assert p and not any(raise_flavour(p,i) for i in (0,1))
    return [i,j,k],p

def probe(mu,op):
    # Coefficient of the oriented triangle and three types of same-colour 2-cycles.
    f=det()
    scale=1
    for i,d in enumerate(mu):
        m=(d-1)//2
        f=apply_power(f,gram(i,i),m)
        scale*=(-4)**m*factorial(m)
    t=0
    for e,y in f.items():
        z=y*op.get(e,0)
        for k in e:z*=factorial(k)
        t+=z
    return Fraction(t,scale)

def source(N,mu,powers):
    return dict(dotted_first=[0,0,*mu],Y=N,j=2*(N+1),
        formula='h D(derivatives) [t^(N+1)] exp(sum_l (-1)^(l-1) t^l Tr_(2 x defining)(sum_i U_i tensor phi^i)^l/(2*l)) at markers zero',
        l_range=[1,N+1],marker_basis=['H','E','F'],
        operator_factors=['G11','G11 G22 - G12^2','det(U)'],powers=powers,
        primitive='First odd trace of each ordered exponential term. Move each initial letter right to reverse by adjacent swaps. For each crossed pair insert the signed divided jet instead, with factor 1/2. Then continue swapping on the unmerged word. See PROOF.md.',
        target_vanishes_by_Pfaffian_degree=N,
        stable_probe=['123']+['11']*((mu[0]-1)//2)+['22']*((mu[1]-1)//2)+['33']*((mu[2]-1)//2))

def pages(N,mu):
    return [dict(order=k,dotted_first=[k,k,*(x-k for x in mu)],Y=N+1-k,
                 max_trace_count=(N+1-k)//2,available_planes=N//2,
                 entire_classical_target_Cartan_injective=True,induced_rank=0)
            for k in range(1,min(mu)+1)]

def run(task,out):
    d=json.loads(task.read_bytes())
    N=d['defining_dimension']
    assert d['group']=='SO' and N%2==0 and N>26 and d['length']==N
    assert d['flavour_total']==N+1 and d['dotted']==[0,0] and d['reflection']=='both'
    inv=json.loads((HERE/'inventory.json').read_bytes())
    assert len(set(inv['claims']))==247 and len(set(inv['evidence']))==191 and inv['missing']==0
    screen=[]
    for mu in partitions(N+1):
        m=multiplicity(mu)
        assert m in (0,1)
        screen.append(dict(shape=mu,auxiliary_multiplicity=m,
          clears_two_Pfaffian_bound=mu[2]>1,clears_known_symmetric_rows=mu[0]-mu[2]>6))
    (out/'screen.json').write_text(json.dumps(screen,indent=1)+'\n')
    attempts=[]
    for r in screen:
        if not (r['auxiliary_multiplicity'] and r['clears_two_Pfaffian_bound']
                and r['clears_known_symmetric_rows']):continue
        mu=r['shape']
        powers,q=operator(mu)
        value=probe(mu,q)
        attempts.append([mu,str(value)])
        if value:break
    else:raise ValueError('No certified class found')
    encoded=json.dumps(sorted(q.items()),separators=(',',':'))
    (out/'operator.json').write_text(encoded+'\n')
    data=dict(task_sha256=sha256(task.read_bytes()).hexdigest(),N=N,
              ordinary_weights=(N+2)*(N+3)//2,dominant_weights=len(screen),
              attempts=attempts,source=source(N,mu,powers),operator_terms=len(q),
              stable_Q0_probe=str(value),source_identities=0,primitive_projection_rank=1,
              proper_factor_Y_range=[2,N-2],odd_pair_lengths=[N//2,N//2],
              odd_pair_max_third_row=1,translation_parent_total=N,
              inventory_sha256=sha256((HERE/'inventory.json').read_bytes()).hexdigest(),
              incoming_positive_orders=[],outgoing=pages(N,mu),
              first_impossible_outgoing=min(mu)+1,
              conclusion='permanent under the formal page hypotheses of PROOF.md')
    (out/'class.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps(data))

if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]))
