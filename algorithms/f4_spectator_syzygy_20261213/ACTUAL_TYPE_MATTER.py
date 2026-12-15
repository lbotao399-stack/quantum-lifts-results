"""Complete literal highest-ghost matter equations for small native blocks.

Reconstruct the full highest ghost tensor in original exterior words,
authenticate its lowest-line contraction against the already accepted
seed, then evaluate every actual matter RHS on that tensor. Retains
every standard scalar word, all simple-root Ward rows, and all five old
columns. No projection, no new ghost census and no global score claim.
"""
from ACTUAL_EXTREMAL_MATTER import *
from collections import defaultdict
from functools import cache
from itertools import permutations
from flint import nmod_mat

# Every type here has precisely one certified ghost column. Do not run
# this driver on any multi-column type without generalizing the system.
REGISTERED={
 (0,2,0,4):(3,187,7),
 (0,1,3,1):(6,352,8),
 (2,0,0,6):(12,541,5),
 (0,2,2,0):(14,910,15),
 (1,0,3,2):(22,1082,14),
}
ZERO=(0,0,0,0)
@cache
def four_groups():
    g=defaultdict(list)
    for q in combinations(range(52),4):g[weight(q)].append(q)
    return g
@cache
def wedge_metric(x,y):
    if not x:return 1
    return sum((-1)**j*c.metric.get((x[0],b),0)*wedge_metric(x[1:],y[:j]+y[j+1:])
               for j,b in enumerate(y) if c.metric.get((x[0],b),0))
def ghost_equations(pairs):
    eq=defaultdict(dict)
    def push(key,j,v):add(eq[key],j,v)
    for k,(u,v) in enumerate(pairs):
        for e in data['raising']:
            for p,z in action(u,e).items():push(('raise',e,p,v),k,z)
            for p,z in action(v,e).items():push(('raise',e,u,p),k,z)
        for side,(x,y) in enumerate(((u,v),(v,u))):
            for i,j in combinations(range(4),2):
                rem=tuple(a for z,a in enumerate(x) if z not in (i,j))
                for b,t in br[x[i]][x[j]].items():
                    push(('pure',side,b,rem,y),k,(-1)**(i+j-1)*t)
        for i,a in enumerate(u):
            ur=u[:i]+u[i+1:]
            for j,b in enumerate(v):
                vr=v[:j]+v[j+1:]
                for d,t in br[a][b].items():push(('mixed',d,ur,vr),k,(-1)**(i+j)*t)
            vr,s=signed((a,)+v)
            if s:push(('spin',ur,vr),k,(-1)**i*s)
    return list(eq.values())
def make_ghost(target,cert,expected):
    groups=four_groups()
    pairs=sorted((u,v) for w,U in groups.items() for u in U
                 for v in groups.get(minus(target,w),()))
    assert len(pairs)==expected
    assert len(set(pairs))==len(pairs)
    eq=ghost_equations(pairs)
    piv=eliminate(eq); free=[i for i in range(len(pairs)) if i not in piv]
    assert len(free)==cert['kernel_dim']==1
    vec={free[0]:Fraction(1)}
    for i,r in sorted(piv.items(),reverse=True):
        x=-sum(v*vec.get(j,0) for j,v in r.items() if j!=i)
        if x:vec[i]=x
    assert all(not sum(v*vec.get(j,0) for j,v in r.items()) for r in eq)
    tensor={pairs[i]:v for i,v in vec.items()}
    # Exact contraction against the archived native first lowest word.
    low=word(c.low[4,0]); contracted={}
    for (u,v),z in tensor.items():add(contracted,mask(v),z*wedge_metric(low,u))
    seeds={int(m):Fraction(z[0]) for m,z in cert['seed_rows'].items() if Fraction(z[0])}
    p=int(cert['pivot_masks'][0]); assert seeds[p]==1 and contracted[p]
    scale=1/contracted[p]
    assert {m:v*scale for m,v in contracted.items() if v}==seeds
    tensor={k:v*scale for k,v in tensor.items()}
    assert all(tensor.get((v,u),0)==z for (u,v),z in tensor.items())
    # The archived highest vector is now expressed in all literal words.
    return tensor,{'literal_pair_words':len(pairs),'equations':len(eq),
                   'nonzero_tensor_words':len(tensor),'seed_entries':len(seeds),
                   'tensor':[[list(u),list(v),str(z)] for (u,v),z in sorted(tensor.items())]}
def load_ghost_record(path,target):
    raw=path.read_bytes()
    assert sha256(raw).hexdigest()=='75c2103c137bc11427a3a3fa388ad89c0406bcec80d9587284e9098369eff98c'
    rec=json.loads(raw)
    assert rec['all_rational_reconstructions_succeeded'] and len(rec['records'])==190
    return next(r for r in rec['records'] if tuple(r['weight'])==target)
def main():
    assert __debug__
    sys.set_int_max_str_digits(0)
    ap=argparse.ArgumentParser()
    ap.add_argument('--packet',type=Path,required=True)
    ap.add_argument('--ghost-cert',type=Path,required=True)
    ap.add_argument('--type',required=True)
    ap.add_argument('--work',type=Path,required=True)
    a=ap.parse_args(); target=tuple(map(int,a.type)); assert target in REGISTERED
    packet=a.packet.resolve(); work=a.work.resolve(); work.mkdir(parents=True,exist_ok=False)
    expected_pairs,expected_matter,expected_scalar=REGISTERED[target]
    ghost=load_ghost_record(a.ghost_cert,target)
    assert ghost['scalar_copies']==expected_scalar
    # Verify the same reconstruction method in the independently accepted
    # unique extremal ghost type, without repeating its matter evaluation.
    control,control_receipt=make_ghost((0,0,4,2),load_ghost_record(a.ghost_cert,(0,0,4,2)),1)
    assert set(control)=={(word(c.high[4][0]),word(c.high[4][0]))}
    tensor,ginfo=make_ghost(target,ghost,expected_pairs)
    olddata=kernel(); prior=json.loads((packet/'old-evaluation-receipt.json').read_text())
    from rebuild import TYPES
    assert sha256(olddata).hexdigest()==prior['kernel_sha256']
    assert set(prior['inputs'])==set(TYPES)
    for t,pins in prior['inputs'].items():
        assert digest(packet/'exact'/t)==pins['ghost_sha256']==TYPES[t]['sha256']
        assert digest(packet/'qx'/t)==pins['scalar_sha256']
    target=tuple(-x for x in target)
    basis=sorted(triples(target)); ix={q:i for i,q in enumerate(basis)}
    N=len(basis); assert len(ix)==N and N>=expected_scalar
    rows=[]; labels=[]; counts=[]
    def append(z,r,label):
        row={ix[q]:Fraction(v) for q,v in z.items()}
        row.update({N+i:-Fraction(v) for i,v in enumerate(r) if v})
        rows.append(row); labels.append(label)
    for e in data['raising']:
        source=minus(target,weights[e]); pp=sorted(triples(source))
        assert len(set(pp))==len(pp)
        counts.append([raw_triple_count(source),len(pp)])
        for q in pp:append(ward(q,e),[0]*5,['ward',e,q])
    ward_rank=len(eliminate(rows));assert ward_rank==N-expected_scalar
    matter=sorted(all_matter(target))
    assert len(matter)==len(set(matter))==expected_matter
    S=split_rows();assert S==independent_split()
    raw_rows=[]
    for i,j,x,y in matter:
        z={}
        for t,v in S[52*i+j].items():canonical_add(z,(x,y,t),v)
        q=strow(z);assert poly(q)==poly(z);raw_rows.append(q)
    receipt={'scope':'complete literal matter restriction for one full certified ghost type; no global membership',
             'score_credit':0,'terminal':list(-x for x in target),
             'kernel_sha256':prior['kernel_sha256'],'ghost':ginfo,
             'extremal_ghost_normalization_control':control_receipt,
             'scalar_raw_ordered_words':raw_triple_count(target),
             'scalar_standard_words':N,'ward_source_counts':counts,
             'ward_rank':ward_rank,'literal_matter_rows':len(matter),
             'independent_split_rows':2704,'polynomial_row_checks':len(rows)+len(matter),
             'status':'left_complete'}
    def save():
        (work/'type-matter-receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    save();print('TYPE_LEFT_COMPLETE',json.dumps(receipt),flush=True)
    os.chdir(work);Path('kernel.txt').write_bytes(olddata)
    Path('full.txt').write_bytes((OLD/'full.txt').read_bytes())
    for d in ('exact','qx'):copytree(packet/d,work/d)
    run(sys.executable,OLD/'prepare.py')
    run('g++','-O3','-std=c++17','-I',OLD,HERE/'matter_old_evaluator.cpp',
        '-lgmpxx','-lgmp','-o','eval-old')
    # Expand the exact certified highest ghost vector in every literal row,
    # accumulating all old words before evaluation. No type is omitted.
    rr=[]; queries=[]
    for i,j,x,y in matter:
        z={}
        for (u,v),f in tensor.items():
            for key,t in row(i,j,x,y,u,v).items():add(z,key,f*t)
            queries.append((i,j,mask(x),mask(y),mask(u),mask(v)))
        rr.append(z)
    keys=sorted(set().union(*(set(z) for z in rr)))
    receipt.update({'distinct_old_words':len(keys),'old_word_terms':sum(map(len,rr)),
                    'literal_forward_queries':len(queries),'status':'actual_rhs_pending'})
    save();print('TYPE_RHS_PLAN',len(keys),len(queries),flush=True)
    def evaluate(mode,keys):
        raw=run('./eval-old',mode,input=''.join(' '.join(map(str,k))+'\n' for k in keys),
                text=True,capture_output=True,timeout=2100).stdout
        vals=[tuple(map(Fraction,s.split())) for s in raw.splitlines()]
        assert len(vals)==len(keys) and all(len(v)==5 for v in vals)
        return vals
    oldvals=dict(zip(keys,evaluate('--old',keys)))
    rhs=[sum_row(z,oldvals) for z in rr]
    receipt['actual_rhs']=[[str(v) for v in z] for z in rhs]
    receipt['old_word_values']=[[list(k),list(map(str,oldvals[k]))] for k in keys]
    receipt['status']='actual_rhs_assembled';save()
    forward=evaluate('--matter',queries);fs=list(tensor.values());m=len(fs)
    for i,z in enumerate(rhs):
        assert z==tuple(sum(fs[k]*forward[i*m+k][j] for k in range(m)) for j in range(5))
    for z,r,q in zip(raw_rows,rhs,matter):append(z,[4*v for v in r],['matter',q])
    piv=eliminate(rows);free=[i for i in range(N+5) if i not in piv]
    witnesses=[]
    for f in free:
        v={f:Fraction(1)}
        for i,z in sorted(piv.items(),reverse=True):
            t=-sum(x*v.get(j,0) for j,x in z.items() if j!=i)
            if t:v[i]=t
        assert all(v.get(j,0)==(j==f) for j in free)
        assert all(not sum(x*v.get(j,0) for j,x in z.items()) for z in rows)
        witnesses.append([[j,str(x)] for j,x in sorted(v.items())])
    old_constraints=[{j-N:v for j,v in z.items()} for i,z in piv.items() if i>=N]
    cp,oldfree=kernel5(old_constraints)
    ranks={}
    for p in (1000003,1000033,1048571):
        if any(v.denominator%p==0 for z in rows for v in z.values()):continue
        M=nmod_mat(len(rows),N+5,p)
        for i,z in enumerate(rows):
            for j,v in z.items():M[i,j]=v.numerator*pow(v.denominator,-1,p)%p
        ranks[str(p)]=M.rank()
    assert ranks and max(ranks.values())==len(piv)
    receipt.update({'status':'complete_exact_type_system',
        'left_rank':sum(i<N for i in piv),'augmented_rank':len(piv),
        'independent_modular_ranks':ranks,'full_free_coordinates':free,
        'old_constraints':[{str(j):str(v) for j,v in z.items()} for z in cp.values()],
        'all_old_homogeneous_and_admissible_directions':[list(map(str,z)) for z in oldfree],
        'all_kernel_witnesses':witnesses,'nonzero_rhs_rows':sum(any(z) for z in rhs),
        'exact_full_residual_checks':len(rows)*len(witnesses),
        'basis':basis,'row_labels':labels,
        'original_rows':[[[j,str(v)] for j,v in sorted(z.items())] for z in rows]})
    save()
    print('TYPE_MATTER_COMPLETE',json.dumps({k:v for k,v in receipt.items() if k not in
          ('basis','row_labels','original_rows','all_kernel_witnesses','actual_rhs','old_word_values')}),flush=True)

if __name__=='__main__':main()
