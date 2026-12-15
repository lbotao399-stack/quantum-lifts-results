"""Literal complete multi-column matter continuation, no selection of ghost copies.

The old single-column solver is reused unchanged for each authenticated basis
column. All columns share the same five old parameters. A type is complete
only when every column is solved; the joint old-parameter constraints are
the union of the individual constraints. No projector is constructed.
"""
import ACTUAL_TYPE_MATTER as m
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import argparse,json,sys

DONE={(0,0,4,2),(0,2,0,4),(0,1,3,1),(2,0,0,6),(0,2,2,0),(1,0,3,2),
      (1,1,1,3),(0,0,3,3),(0,0,0,8)}
PIN='75c2103c137bc11427a3a3fa388ad89c0406bcec80d9587284e9098369eff98c'
def records(path):
    raw=path.read_bytes()
    assert sha256(raw).hexdigest()==PIN
    a=json.loads(raw)
    assert a['all_rational_reconstructions_succeeded'] and len(a['records'])==190
    assert sum(r['kernel_dim'] for r in a['records'])==182
    assert sum(r['kernel_dim']*r['scalar_copies'] for r in a['records'])==30112
    return a['records']

def pair_count(t):
    g=m.four_groups()
    return sum(len(U)*len(g.get(m.minus(t,w),())) for w,U in g.items())

def plan(path):
    pending=[]
    for r in records(path):
        t=tuple(r['weight'])
        if r['kernel_dim'] and t not in DONE:
            n=pair_count(t)
            pending.append((n*r['kernel_dim'],n,t,r['kernel_dim'],r['scalar_copies']))
    assert len(pending)==88
    # A type is indivisible for scheduling purposes: retain every column.
    return [{'type':''.join(map(str,t)),'weight':t,'pair_count':n,'columns':k,'scalar_copies':s}
            for _,n,t,k,s in sorted(pending)]

def full_ghost(target,cert,expected):
    groups=m.four_groups()
    pairs=sorted((u,v) for w,U in groups.items() for u in U
                 for v in groups.get(m.minus(target,w),()))
    assert len(pairs)==expected==len(set(pairs))
    equations=m.ghost_equations(pairs)
    piv=m.eliminate(equations)
    free=[i for i in range(len(pairs)) if i not in piv]
    k=cert['kernel_dim']
    assert len(free)==k
    raw=[]
    for f in free:
        vec={f:F(1)}
        for i,row in sorted(piv.items(),reverse=True):
            x=-sum(v*vec.get(j,0) for j,v in row.items() if j!=i)
            if x:vec[i]=x
        assert all(not sum(v*vec.get(j,0) for j,v in row.items()) for row in equations)
        raw.append({pairs[i]:v for i,v in vec.items()})
    low=m.word(m.c.low[4,0])
    contracted=[]
    for tensor in raw:
        z={}
        for (u,v),a in tensor.items():m.add(z,m.mask(v),a*m.wedge_metric(low,u))
        contracted.append(z)
    seeds={int(mask):[F(v) for v in row] for mask,row in cert['seed_rows'].items()}
    pm=list(map(int,cert['pivot_masks']))
    assert len(pm)==k and all(seeds[p]==[F(i==j) for j in range(k)] for i,p in enumerate(pm))
    # Solve exact change of basis from literal free-coordinate basis to
    # the archived identity minor. No vector is discarded.
    a=[[z.get(p,F(0)) for z in contracted]+[F(i==j) for j in range(k)] for i,p in enumerate(pm)]
    for i in range(k):
        j=next(j for j in range(i,k) if a[j][i])
        a[i],a[j]=a[j],a[i]
        x=a[i][i];a[i]=[v/x for v in a[i]]
        for j in range(k):
            if j!=i:
                x=a[j][i];a[j]=[v-x*w for v,w in zip(a[j],a[i])]
    assert all(a[i][j]==(i==j) for i in range(k) for j in range(k))
    out=[]
    for j in range(k):
        tensor={};z={}
        for i in range(k):
            for p,v in raw[i].items():m.add(tensor,p,v*a[i][k+j])
            for p,v in contracted[i].items():m.add(z,p,v*a[i][k+j])
        assert z=={p:v[j] for p,v in seeds.items() if v[j]}
        assert all(tensor.get((v,u),0)==x for (u,v),x in tensor.items())
        ix={p:i for i,p in enumerate(pairs)}
        vec={ix[p]:v for p,v in tensor.items()}
        assert all(not sum(v*vec.get(i,0) for i,v in row.items()) for row in equations)
        out.append((tensor,{'literal_pair_words':len(pairs),'equations':len(equations),
          'nonzero_tensor_words':len(tensor),'seed_entries':len(z),'column':j,'complete_columns':k,
          'tensor':[[list(u),list(v),str(vv)] for (u,v),vv in sorted(tensor.items())]}))
    return out

def main():
    assert __debug__
    ap=argparse.ArgumentParser()
    ap.add_argument('--ghost-cert',type=Path,required=True)
    ap.add_argument('--plan',action='store_true')
    ap.add_argument('--type')
    ap.add_argument('--column',type=int)
    ap.add_argument('--packet',type=Path)
    ap.add_argument('--work',type=Path)
    a=ap.parse_args()
    if a.plan:
        p=plan(a.ghost_cert)
        print(json.dumps(p));return
    t=tuple(map(int,a.type))
    p=next(x for x in plan(a.ghost_cert) if tuple(x['weight'])==t)
    assert 0<=a.column<p['columns']
    cert=m.load_ghost_record(a.ghost_cert,t)
    all_columns=full_ghost(t,cert,p['pair_count'])
    orig=m.make_ghost
    def make(target,rec,n):
        if target==(0,0,4,2):return orig(target,rec,n)
        assert target==t and n==p['pair_count']
        return all_columns[a.column]
    m.make_ghost=make
    m.REGISTERED[t]=(p['pair_count'],sum(1 for _ in m.all_matter(tuple(-x for x in t))),p['scalar_copies'])
    sys.argv=[sys.argv[0],'--ghost-cert',str(a.ghost_cert),'--packet',str(a.packet),
              '--type',a.type,'--work',str(a.work)]
    m.main()

if __name__=='__main__':main()
