"""Exact routing of all five ACTUAL old matter RHS columns; no cochain selection.
Outputs every original active terminal/spectator block, including zero rows.
"""
from pathlib import Path
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from functools import cache
from fractions import Fraction
from hashlib import sha256
import json, sys, argparse

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'f4_seventh_extension_20261212'
sys.path.insert(0,str(OLD))
from read_kernel import kernel
from prepare import weights as native_weights, c as native_colour

ZERO=(0,0,0,0)
RHO=(1,1,1,1)
SIMPLE=((0,2,-2,0),(0,0,2,-2),(0,0,0,2),(1,-1,-1,-1))
def plus(a,b): return tuple(x+y for x,y in zip(a,b))
def minus(a,b): return tuple(x-y for x,y in zip(a,b))
def scale(a,n): return tuple(x*n for x in a)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def labels(x):
    v=tuple(Fraction(2*dot(x,a),dot(a,a)) for a in SIMPLE)
    assert all(y.denominator==1 for y in v)
    return tuple(map(int,v))
def euclid(x):
    a,b,c,d=x
    return (2*d+3*c+4*b+2*a,c+2*b+2*a,c+2*b,c)
def roots():
    out=[]
    for i in range(4):
        for s in (-2,2): out.append(tuple(s if j==i else 0 for j in range(4)))
    for i,j in combinations(range(4),2):
        for s,t in product((-2,2),repeat=2):
            out.append(tuple(s if k==i else t if k==j else 0 for k in range(4)))
    out.extend(product((-1,1),repeat=4))
    assert len(set(out))==48
    return out
ROOTS=roots()
WEIGHTS=[labels(r) for r in ROOTS]+[ZERO]*4
assert Counter(native_weights)==Counter(WEIGHTS)
CARTAN=tuple(labels(a) for a in SIMPLE)
assert CARTAN==tuple(native_weights[i] for i in native_colour.data['raising'])
def character_tensor(lam,small,geometric=False):
    out=Counter()
    for w,n in small.items():
        if not n: continue
        x=plus(plus(lam,RHO),w); sign=1
        if geometric:
            x=euclid(x)
            while True:
                a=next((a for a in SIMPLE if dot(a,x)<0),None)
                if a is None: break
                m=Fraction(2*dot(a,x),dot(a,a));assert m.denominator==1
                x=minus(x,scale(a,int(m)));sign=-sign
            x=labels(x)
        else:
            while min(x)<0 and 0 not in x:
                i=next(i for i,v in enumerate(x) if v<0)
                x=minus(x,scale(CARTAN[i],x[i]));sign=-sign
        if 0 not in x: out[minus(x,RHO)]+=sign*n
    assert all(v>=0 for v in out.values())
    return +out
@cache
def dim(lam):
    positive=[r for r in ROOTS if dot(r,euclid(RHO))>0]
    q=Fraction(1)
    for r in positive:q*=Fraction(dot(r,euclid(plus(lam,RHO))),dot(r,euclid(RHO)))
    assert q.denominator==1
    return int(q)
def multiply(a,b):
    c=Counter()
    for x,m in a.items():
        for y,n in b.items():c[plus(x,y)]+=m*n
    return c
def verified_tensor(lam,small):
    a=character_tensor(lam,small)
    assert a==character_tensor(lam,small,True)
    assert sum(dim(k)*n for k,n in a.items())==dim(lam)*sum(small.values())
    return a
def fmt(x):return ''.join(map(str,x))

def main():
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    raw=kernel();K=[tuple(map(int,s.split())) for s in raw.splitlines()]
    assert len(K)==239 and all(len(x)==5 for x in K)
    supports=[set() for _ in range(5)];old=[];offset=0
    for line in (OLD/'full.txt').read_text().splitlines():
        lab,ng,ns,end=line.split();ng,ns,end=map(int,(ng,ns,end))
        assert end-offset==ng*ns
        x=tuple(map(int,lab))
        if ng:
            old.append(x)
            for j in range(5):
                if any(row[j] for row in K[offset:end]):supports[j].add(x)
        offset=end
    assert offset==239 and len(old)==35
    assert list(map(len,supports))==[19,33,34,34,34]
    T=Counter(plus(a,b) for a,b in product(WEIGHTS,repeat=2))
    S=Counter(plus(a,b) for a,b in combinations_with_replacement(WEIGHTS,2))
    A=Counter(plus(a,b) for a,b in combinations(WEIGHTS,2))
    assert T==S+A and sum(T.values())==2704
    assert verified_tensor(ZERO,S)==Counter({ZERO:1,(0,0,0,2):1,(2,0,0,0):1})
    assert verified_tensor(ZERO,A)==Counter({(1,0,0,0):1,(0,1,0,0):1})
    E=[Counter({ZERO:1})]+[Counter() for _ in range(4)]
    for w in WEIGHTS:
        for d in range(4,0,-1):
            E[d].update({plus(v,w):n for v,n in E[d-1].items()})
    spectator=multiply(E[3],E[3]);spectator.subtract(multiply(E[2],E[4]))
    spect=verified_tensor(ZERO,spectator)
    assert len(spect)==53 and sum(spect.values())==202
    gt={x:verified_tensor(x,S) for x in old}
    st={x:verified_tensor(x,T) for x in old}
    for x in old:
        assert st[x]==gt[x]+verified_tensor(x,A)
    source={x:verified_tensor(x,T) for x in spect}
    plan=json.loads((HERE/'full-scalar-character-control.json').read_text())
    active=sorted((x for x in plan['inputs'] if x['ghost']>0),key=lambda x:x['weight'])
    assert len(active)==97
    summary=[Counter() for _ in range(5)];records=[]
    total_rows=highest_total=highest_blocks=0
    for x in active:
        lam=tuple(x['weight']);g=x['ghost']
        for sig,m in sorted(spect.items()):
            r=T[minus(lam,sig)]
            n=source[sig][lam]
            assert not n or r
            total_rows+=r
            highest_total+=n*m*g;highest_blocks+=bool(n)
            cols=[]
            for j in range(5):
                ghost=[mu for mu in sorted(supports[j]) if gt[mu][lam]]
                same=[fmt(mu) for mu in ghost if sig==mu]
                replace=[fmt(mu) for mu in ghost if st[mu][sig]]
                assert set(same)<=set(replace)
                if r and not replace:
                    summary[j]['zero_literal_nonempty_blocks']+=1
                    summary[j]['zero_literal_pair_rows']+=r
                if n:
                    summary[j]['unrouted_terms']+=len(supports[j])
                    summary[j]['routed_old_type_terms']+=len(replace)
                    summary[j]['same_column_terms']+=len(same)
                    if not replace:
                        summary[j]['zero_highest_blocks']+=1
                        summary[j]['zero_highest_paired_coordinates']+=n*m*g
                        summary[j]['zero_highest_literal_pair_rows']+=r
                cols.append({'same_column':same,'spectator_replacement':replace})
            records.append({'terminal':list(lam),'spectator':list(sig),'spectator_copies':m,
                'ghost_copies':g,'ordered_pair_rows':r,'complete_pair_highest_multiplicity':n,
                'columns':cols})
    assert (len(records),total_rows,highest_blocks,highest_total)==(5141,26459,2097,85646)
    assert [s['zero_highest_paired_coordinates'] for s in summary]==[616,0,0,0,0]
    assert [s['routed_old_type_terms'] for s in summary]==[14279,33474,34103,34283,34283]
    assert summary[0]['zero_highest_blocks']==125
    assert summary[0]['zero_literal_pair_rows']==762
    assert summary[0]['zero_literal_nonempty_blocks']==147
    result={'passed':True,'kernel_sha256':sha256(raw).hexdigest(),
        'plan_sha256':sha256((HERE/'full-scalar-character-control.json').read_bytes()).hexdigest(),
        'old_supports':[[fmt(x) for x in sorted(s)] for s in supports],
        'all_blocks':len(records),'all_literal_pair_rows':total_rows,
        'all_nonzero_highest_blocks':highest_blocks,'all_highest_paired_coordinates':highest_total,
        'summary':[dict(s) for s in summary],'records':records,
        'scope':'exact absent old-type contributions to actual five-column inhomogeneous RHS; no native cochain omitted; surviving contributions not evaluated; no rank or gate credit','score_credit':0}
    a.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='records'},indent=2))
if __name__=='__main__':main()
