"""Independent signed matchings with polynomial dictionary keys as sorted letters.
No generator code, trace log, numerical sample, guessed matrix rank or candidate input.
"""
import sys, json, math, hashlib
from pathlib import Path
from fractions import Fraction
from itertools import combinations, product
BASE=Path(__file__).resolve().parent

def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()

def add(*xs):
    out={}
    for p in xs:
        for k,v in p.items():out[k]=out.get(k,0)+v
    return {k:v for k,v in out.items() if v}
def scale(s,p):return {k:v*s for k,v in p.items() if s*v}
def mul(*xs):
    acc={'':1}
    for x in xs:
        t={}
        for a,b in acc.items():
            for c,d in x.items():
                k=''.join(sorted(a+c))
                t[k]=t.get(k,0)+b*d
        acc={k:v for k,v in t.items() if v}
    return acc

def top(size,edges):
    # Colour-major orientation, Pf of diag(J,...,J)=1. Compute only top degree.
    B={}
    for i,j,(h,e,f) in edges:
        for a,row in enumerate([[f,scale(-1,h)],[scale(-1,h),scale(-1,e)]]):
            for b,u in enumerate(row):
                s,t=2*i+a,2*j+b
                B[s,t]=u
                B[t,s]=scale(-1,u)
    def rec(inds):
        if not inds:return {'':1}
        return add(*(scale((-1)**(j+1),mul(B[inds[0],inds[j]],rec(inds[1:j]+inds[j+1:])))
                     for j in range(1,len(inds)) if (inds[0],inds[j]) in B))
    return rec(tuple(range(size*2)))

def check_operator(mu,powers,provided):
    x,y,z=([ {str(3*i+j):1} for j in range(3)] for i in range(3))
    def wedge(i,j):return add(mul(x[i],y[j]),scale(-1,mul(y[i],x[j])))
    a,b,c=wedge(0,1),wedge(0,2),wedge(1,2)
    # Cauchy-Binet for induced quadratic form on exterior square
    minor=add(scale(4,mul(a,b)),scale(-1,mul(c,c)))
    line=scale(2,add(mul(x[0],x[0]),mul(x[1],x[2])))
    vol=add(mul(a,z[2]),scale(-1,mul(b,z[1])),mul(c,z[0]))
    i,j,k=powers
    assert [2*i+2*j+k,2*j+k,k]==mu
    op=mul(*([vol]*k+[minor]*j+[line]*i))
    expected={''.join(str(l)*n for l,n in enumerate(e)):v for e,v in provided}
    assert op==expected and len(expected)==len(provided)
    # Explicit two-plane and triangle matchings in the next defining dimension.
    tri=top(3,[(0,1,x),(1,2,y),(2,0,z)])
    assert tri==vol
    poly=tri
    factor=1
    for u,d in zip((x,y,z),mu):
        t=(d-1)//2
        plane=top(2,[(0,1,u)])
        factor*=(-2)**t*math.factorial(t)
        poly=mul(poly,*([plane]*t))
    val=sum(v*op.get(word,0)*math.prod(math.factorial(word.count(r)) for r in set(word))
            for word,v in poly.items())
    assert val
    return val,Fraction(val,factor)

def rule_check(N):
    rules=json.loads((BASE/'letters.json').read_bytes())
    seen=set()
    for entry in rules['all_weight_two_rules']:
        action=entry['action']
        l,r=action[0][1:]
        assert l in rules['weight_one_letters'] and r in rules['weight_one_letters']
        a,b=sorted([rules['weight_one_letters'].index(v) for v in (l,r)])
        assert (a,b) not in seen
        seen.add((a,b))
        assert entry['letter']==[l[0]+r[0],l[1]+r[1],sorted(l[2]+r[2])]
        if a==b:assert a>=3 and len(action)==1 and action[0][0]==1
        else:
            assert len(action)==2 and action[1][1:]==[r,l]
            assert action[1][0]==action[0][0]*(1 if a>=3 else -1)
            if b<3:assert action[0][0]==1 and l[2]==[a]
    assert len(seen)==12
    # In the free word algebra before specializing labels, d h is half
    # the difference between a word and its reverse. Record 2*d h.
    steps=0
    for m in range(3,N+2,2):
        w=list(range(m))
        terms={}
        for t in range(m,1,-1):
            for i in range(t-1):
                old=tuple(w)
                w[i],w[i+1]=w[i+1],w[i]
                terms[old]=terms.get(old,0)+1
                terms[tuple(w)]=terms.get(tuple(w),0)-1
                steps+=1
        assert {u:v for u,v in terms.items() if v}=={tuple(range(m)):1,tuple(reversed(range(m))):-1}
    return steps

def check(task,packet):
    t=json.loads(task.read_bytes())
    N=28+2*(int(t['draw'][:2],16)%16)
    assert t['group']=='SO' and t['defining_dimension']==t['length']==N and N>26
    assert t['flavour_total']==N+1 and t['dotted']==[0,0] and t['reflection']=='both'
    c=json.loads((packet/'class.json').read_bytes())
    s=c['source']
    assert c['N']==s['Y']==s['target_vanishes_by_Pfaffian_degree']==N
    assert s['j']==2*N+2 and s['l_range']==[1,N+1]
    assert c['task_sha256']==sha(task) and c['inventory_sha256']==sha(BASE/'inventory.json')
    rows=json.loads((packet/'screen.json').read_bytes())
    weights=[(i,j,N+1-i-j) for i in range(N+2) for j in range(N+2-i)]
    assert len(weights)==c['ordinary_weights']
    shapes=sorted(set(tuple(sorted(t,reverse=True)) for t in weights),key=lambda w:w[::-1])
    assert len(shapes)==len(rows)==c['dominant_weights']
    first=None
    for (a,b,d),row in zip(shapes,rows):
        # SO(3) invariants on three vectors: volume times freely generated Gram.
        # Sym(Sym^2) has even rows exactly once, with a single determinant twist.
        odd=all(w%2==1 for w in (a,b,d))
        assert [a,b,d]==row['shape'] and int(odd)==row['auxiliary_multiplicity']
        assert (d>=2)==row['clears_two_Pfaffian_bound']
        assert (a>d+6)==row['clears_known_symmetric_rows']
        if odd and d>=2 and a>d+6 and first is None:first=[a,b,d]
    assert s['dotted_first']==[0,0]+first
    assert s['stable_probe']==['123']+[str(i)*2 for i,d in enumerate(first,1) for _ in range(d//2)]
    val,res=check_operator(first,s['powers'],json.loads((packet/'operator.json').read_bytes()))
    assert res==Fraction(c['stable_Q0_probe']) and c['attempts']==[[first,str(res)]]
    steps=rule_check(N)
    assert c['source_identities']==0 and c['primitive_projection_rank']==1
    # All possible length pairs, including products containing epsilon tensors.
    pairs=list(range(2,N-1))
    assert c['proper_factor_Y_range']==[min(pairs),max(pairs)]
    assert all(max(i,N-i)+1<=N for i in pairs)
    odd_pairs=[[u,N-u] for u in pairs if min(u,N-u)*2>=N]
    assert odd_pairs==[c['odd_pair_lengths']]
    # Horizontal strip added to Sym^(n-1) times Sym^n, followed by vertical domino.
    assert first[-1]>c['odd_pair_max_third_row']==1
    assert c['incoming_positive_orders']==[] and c['translation_parent_total']==N
    assert c['first_impossible_outgoing']==len(c['outgoing'])+1==min(first)+1
    for k,r in enumerate(c['outgoing'],1):
        w=[k,k]+[a-k for a in first]
        assert min(w)>=0 and r['order']==k and r['dotted_first']==w
        assert sum(w)==N-k+1==r['Y']
        assert r['max_trace_count']==sum(w)//2<=N//2==r['available_planes']
        assert r['entire_classical_target_Cartan_injective'] and r['induced_rank']==0
    return dict(passed=True,selected=first,next_dimension_literal_matching_value=val,
        stable_probe=str(res),adjacent_transpositions=steps,terminal_rules=12,
        screen_rows=len(shapes),weights=len(weights),ordered_product_length_pairs=len(pairs),
        volume_tensor_pairs=odd_pairs,orders_checked=len(c['outgoing']),
        shared='Native letters, elementary invariant theory and formal page theorem in PROOF.md. No producer imports.',
        pins={f.name:sha(f) for f in packet.glob('*.json')})

if __name__=='__main__':
    result=check(Path(sys.argv[1]),Path(sys.argv[2]))
    Path(sys.argv[3]).write_text(json.dumps(result,indent=2)+'\n')
    print(result)
