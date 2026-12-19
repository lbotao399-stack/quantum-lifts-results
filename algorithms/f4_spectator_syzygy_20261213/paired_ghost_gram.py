"""Complete native ghost pairing for multi-column matter-coordinate coupling.
Each column is retained; the entire square Gram matrix is invertible.
Two independent coefficient contractions (sparse metric expansion and
weight-grouped exterior determinants) are compared over Q.
"""
import argparse,json,sys
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from itertools import product,permutations
from collections import defaultdict
from flint import fmpq_mat as Mat
import ACTUAL_MULTI_TYPE_MATTER as full
import ACTUAL_TYPE_MATTER as m
sys.set_int_max_str_digits(0)
ZERO=(0,0,0,0)
theta=[(int(j),-int(s)) for j,s in m.data["longest_weyl"]]
weights=[m.weight((i,)) for i in range(52)]
metric={ij:F(str(x)) for ij,x in m.c.metric.items() if x}
assert all(m.plus(weights[i],weights[j])==ZERO for i,j in metric)
partners=[[(j,x) for (i0,j),x in metric.items() if i0==i] for i in range(52)]
assert all(partners)
def add(z,k,x):
    if x:
        z[k]=z.get(k,F(0))+x
        if not z[k]:del z[k]
@cache
def mirror(w):
    u,s=m.signed(tuple(theta[i][0] for i in w))
    for i in w:s*=theta[i][1]
    assert s
    return u,s
@cache
def dual(w):
    z={}
    for terms in product(*(partners[i] for i in w)):
        u,s=m.signed(tuple(j for j,x in terms))
        if not s:continue
        v=F(s)
        for j,x in terms:v*=x
        add(z,u,v)
    # The row is the entire wedge-metric row, by determinant expansion.
    assert all(F(str(m.wedge_metric(w,u)))==v for u,v in z.items())
    return z
def lower_tensor(T):
    z={}
    for (u,v),a in T.items():
        x,s=mirror(u);y,t=mirror(v)
        add(z,(x,y),a*s*t)
    assert len(z)==len(T)
    return z
def covector(T):
    out={}
    for (u,v),a in T.items():
        for x,b in dual(u).items():
            for y,c in dual(v).items():add(out,(x,y),a*b*c)
    return out
def wkey(u):
    return tuple(sorted(weights[i] for i in u))
def negkey(u):
    return tuple(sorted(tuple(-x for x in weights[i]) for i in u))
def det(A):
    n=len(A);s=F(0)
    for p in permutations(range(n)):
        t=F((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n)))
        for i,j in enumerate(p):t*=A[i][j]
        s+=t
    return s
def calculate(t,tensors):
    k=len(tensors);assert k
    low=[lower_tensor(T) for T in tensors]
    C=[covector(T) for T in low]
    groups=[]
    for T in tensors:
        g=defaultdict(list)
        for (u,v),a in T.items():g[wkey(u),wkey(v)].append((u,v,a))
        groups.append(g)
    G=[];checks=0;terms=0
    for i in range(k):
        row=[]
        for j in range(k):
            x=sum(a*tensors[j].get(w,F(0)) for w,a in C[i].items())
            y=F(0)
            for (u,v),a in low[i].items():
                # Every possible nonzero wedge metric has the opposite
                # multiset of individual colour weights on each factor.
                for p,q,b in groups[j].get((negkey(u),negkey(v)),()):
                    g=F(str(m.wedge_metric(u,p)))
                    h=F(str(m.wedge_metric(v,q)))
                    y+=a*b*g*h
                    checks+=1
                    terms+=bool(g*h)
            assert x==y,(t,i,j)
            row.append(x)
        G.append(row)
    assert all(G[i][j]==G[j][i] for i in range(k) for j in range(k))
    minors=[det([r[:n] for r in G[:n]]) for n in range(1,k+1)]
    assert all(x>0 for x in minors)
    M=Mat([[str(x) for x in r] for r in G])
    assert F(str(M.det()))==minors[-1]
    I=M.inv()
    assert M*I==I*M==Mat([[int(i==j) for j in range(k)] for i in range(k)])
    return dict(terminal=t,columns=k,nonzero_tensor_terms=list(map(len,tensors)),
        complete_gram=[[str(x) for x in r] for r in G],
        inverse_gram=[[str(I[i,j]) for j in range(k)] for i in range(k)],
        leading_minor_determinants=list(map(str,minors)),independent_determinant_pair_checks=checks,
        nonzero_determinant_pairs=terms,metric_expanded_terms=list(map(len,C)),score_credit=0)
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--ghost-cert",type=Path,required=True)
    p.add_argument("--label",required=True)
    p.add_argument("--receipts",type=Path)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();t=tuple(map(int,a.label))
    rec=m.load_ghost_record(a.ghost_cert,t);k=rec["kernel_dim"];assert k
    if a.receipts is None:
        tensors=[T for T,info in full.full_ghost(t,rec,full.pair_count(t))]
    else:
        by={}
        for path in a.receipts.rglob("type-matter-receipt.json"):
            v=json.loads(path.read_text())
            if tuple(v["terminal"])!=t:continue
            assert v["status"]=="complete_exact_type_system"
            g=v["ghost"];j=g.get("column",0)
            assert g.get("complete_columns",1)==k and j not in by
            by[j]={(tuple(u),tuple(v)):F(z) for u,v,z in g["tensor"]}
            assert len(by[j])==g["nonzero_tensor_words"]
        assert set(by)==set(range(k))
        tensors=[by[j] for j in range(k)]
    assert len(tensors)==k
    out=calculate(t,tensors)
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2))
if __name__=="__main__":main()
