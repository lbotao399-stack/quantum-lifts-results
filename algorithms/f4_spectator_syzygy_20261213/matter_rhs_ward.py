"""Literal Ward relations for the known actual matter RHS, not a cochain projector.

Every original ordered row is reconstructed. All scalar and old unknowns
are still passed to the original coupled solve.
"""
from fractions import Fraction as F
from pathlib import Path
import json

def add(z,k,v):
    if v:
        z[k]=z.get(k,0)+v
        if not z[k]: del z[k]

def standard(m,t):
    return sorted((a,b,x,y) for a,b,x,y in m.all_matter(t) if m.le(x,y))

def straighten_row(m,q):
    a,b,x,y=q
    w,s=m.canonical((x,y))
    return {(a,b,*k):s*v for k,v in m.straighten(w).items()} if s else {}

def action_row(m,q,e):
    a,b,x,y=q
    z={}
    def put(r,c):
        for k,v in straighten_row(m,r).items(): add(z,k,c*v)
    for k,v in m.br[e][a].items(): put((k,b,x,y),v)
    for k,v in m.br[e][b].items(): put((a,k,x,y),v)
    for k,v in m.action(x,e).items(): put((a,b,k,y),v)
    for k,v in m.action(y,e).items(): put((a,b,x,k),v)
    return z

def presentation(m,t,matter):
    basis=standard(m,t)
    assert len(basis)==len(set(basis))
    ix={q:j for j,q in enumerate(basis)}
    rows=[]
    counts=[]
    for e in m.data['raising']:
        pred=standard(m,m.minus(t,m.weights[e]))
        assert len(pred)==len(set(pred))
        counts.append(len(pred))
        for q in pred:
            rows.append({ix[k]:v for k,v in action_row(m,q,e).items()})
    piv=m.eliminate(rows)
    free=[i for i in range(len(basis)) if i not in piv]
    # Original ordered source rows, including all nonstandard determinants.
    expansions=[{ix[k]:v for k,v in straighten_row(m,q).items()} for q in matter]
    # Independent full character count of this literal weight and all Ward
    # predecessor weights; also certify completeness of the row relations.
    char=json.loads(Path(__file__).with_name('matter-ward-character-control.json').read_text())
    rec=next(r for r in char['records'] if tuple(r['weight'])==tuple(-x for x in t))
    assert len(basis)==rec['standard'] and len(matter)==rec['ordered']
    assert sorted(counts)==sorted(rec['ward_predecessors'])
    assert len(free)==rec['free'],(t,len(free),rec['free'])
    return basis,rows,piv,free,expansions,counts

def reconstruct(basis,rows,piv,free,expansions,values):
    assert len(values)==len(free)
    assert all(len(v)==5 for v in values)
    vals=dict(zip(free,values))
    for i,row in sorted(piv.items(),reverse=True):
        assert row[i]==1 and min(row)==i
        vals[i]=tuple(-sum(v*vals[j][k] for j,v in row.items() if j!=i) for k in range(5))
    assert len(vals)==len(basis)
    for row in rows:
        assert all(not sum(v*vals[j][k] for j,v in row.items()) for k in range(5))
    rhs=[tuple(sum(v*vals[j][k] for j,v in row.items()) for k in range(5)) for row in expansions]
    return rhs

def compute(m,t,matter,tensor,evaluate):
    basis,rows,piv,free,expansions,counts=presentation(m,t,matter)
    # Each free coordinate is a literal standard source word. The remaining
    # known covector values follow from exact Ward identities; no unknown
    # scalar functional is deleted or restricted by this evaluation step.
    rr=[]; queries=[]
    for f in free:
        a,b,x,y=basis[f]
        z={}
        for (u,v),c in tensor.items():
            for key,d in m.row(a,b,x,y,u,v).items(): add(z,key,c*d)
            queries.append((a,b,m.mask(x),m.mask(y),m.mask(u),m.mask(v)))
        rr.append(z)
    keys=sorted(set().union(*(set(z) for z in rr)))
    print('WARD_RHS_PLAN',len(basis),len(rows),len(free),len(matter),len(keys),len(queries),flush=True)
    old=dict(zip(keys,evaluate('--old',keys)))
    values=[m.sum_row(z,old) for z in rr]
    forward=evaluate('--matter',queries)
    fs=list(tensor.values()); n=len(fs)
    for i,z in enumerate(values):
        assert z==tuple(sum(fs[j]*forward[i*n+j][k] for j in range(n)) for k in range(5))
    rhs=reconstruct(basis,rows,piv,free,expansions,values)
    return rhs,old,{
        'standard_source_words':len(basis),'ward_predecessor_counts':counts,
        'ward_equations':len(rows),'ward_rank':len(piv),'literal_evaluation_words':len(free),
        'original_ordered_rows':len(matter),'exact_ward_coefficient_checks':5*len(rows),
        'direct_forward_coefficient_checks':5*len(free),
        'old_word_terms':sum(map(len,rr)),'literal_forward_queries':len(queries),
        'generator_words':[basis[i] for i in free],
        'generator_values':[[str(v) for v in z] for z in values]}

def verify_fan(m):
    # Independent infinitesimal covariance check, using the full native
    # colour table and all ordered marked pairs.
    checks=0
    for e in m.data['raising']:
        for a in range(52):
            for b in range(52):
                lhs={}; rhs={}
                for (u,v),c in m.fan(a,b).items():
                    for k,d in m.br[e][u].items(): add(lhs,(k,v),c*d)
                    for k,d in m.br[e][v].items(): add(lhs,(u,k),c*d)
                for k,d in m.br[e][a].items():
                    for p,c in m.fan(k,b).items(): add(rhs,p,c*d)
                for k,d in m.br[e][b].items():
                    for p,c in m.fan(a,k).items(): add(rhs,p,c*d)
                assert lhs==rhs,(e,a,b)
                checks+=1
    return checks

def review_archives(root):
    import ACTUAL_TYPE_MATTER as m
    fan_checks=verify_fan(m)
    result=[]
    paths=sorted(root.rglob('type-matter-receipt.json'))
    assert paths
    for path in paths:
        a=json.loads(path.read_text())
        if a['status']!='complete_exact_type_system': continue
        t=tuple(-v for v in a['terminal'])
        matter=sorted(m.all_matter(t))
        assert len(matter)==a['literal_matter_rows']
        basis,rows,piv,free,expansions,counts=presentation(m,t,matter)
        archived=[tuple(map(F,v)) for v in a['actual_rhs']]
        ix={q:i for i,q in enumerate(matter)}
        values=[archived[ix[basis[f]]] for f in free]
        result_rows=reconstruct(basis,rows,piv,free,expansions,values)
        assert result_rows==archived
        result.append({'terminal':a['terminal'],'standard_source_words':len(basis),
                       'ward_equations':len(rows),'ward_rank':len(piv),
                       'literal_evaluation_words':len(free),'original_ordered_rows':len(matter),
                       'independent_original_rhs_checks':5*len(matter)})
    assert {tuple(r['terminal']) for r in result}=={(1,1,1,3),(0,0,3,3),(0,0,0,8)}
    return {'fan_covariance_checks':fan_checks,'records':result,'score_credit':0}

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);a=p.parse_args()
    print(json.dumps(review_archives(a.archive),indent=2))
