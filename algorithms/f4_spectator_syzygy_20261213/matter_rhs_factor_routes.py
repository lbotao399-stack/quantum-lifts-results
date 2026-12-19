"""Actual five-column matter RHS by exact whole-ghost-factor transport.
All literal Ward and matter rows are reconstructed; no unknown is restricted.
"""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
import argparse,json,os,sys,subprocess,hashlib
import matter_rhs_ward as ward

def factor_row(m,a,b,x,y):
    # Independent fan assembly on the two determinant factors, without
    # inserting into the ghost tensor yet. Coefficients are unchanged.
    out=Counter()
    def put(c,X,Y,mul):
        X,s=m.signed(X);Y,t=m.signed(Y)
        if s*t:
            for (p,q),v in m.fan(a,c).items():
                out[m.mask(X),m.mask(Y),p,q]+=mul*s*t*v
    put(b,x,y,3)
    for k in range(3):
        put(x[k],x[:k]+(b,)+x[k+1:],y,1)
        put(y[k],x,y[:k]+(b,)+y[k+1:],1)
    return {k:v for k,v in out.items() if v}

def compute(m,t,matter,tensor,evaluate=None):
    basis,rows,piv,free,expansions,counts=ward.presentation(m,t,matter)
    assert tensor
    assert all(m.plus(m.weight(u),m.weight(v))==tuple(-x for x in t)
               for u,v in tensor)
    queries=[basis[f] for f in free]
    rr=[factor_row(m,*q) for q in queries]
    keys=sorted(set().union(*(set(z) for z in rr)))
    # Independently expand the factor expression back into EVERY original
    # literal five-plus-five old-word summand, comparing signed coefficients.
    incidences=0
    for q,R in zip(queries,rr):
        direct={}; expanded={}
        for (u,v),c in tensor.items():
            for k,z in m.row(*q,u,v).items():ward.add(direct,k,c*z)
            for (x,y,p,s),z in R.items():
                U,i=m.signed((p,)+u);V,j=m.signed((s,)+v)
                if i*j:
                    ward.add(expanded,(x,y,m.mask(U),m.mask(V)),c*z*i*j)
        assert direct==expanded
        incidences+=len(direct)
    inp=[str(len(tensor))]
    inp += ['%d %d %s'%(m.mask(u),m.mask(v),c) for (u,v),c in sorted(tensor.items())]
    inp += ['F '+' '.join(map(str,k)) for k in keys]
    inp += ['M %d %d %d %d'%(m.mask(x),m.mask(y),a,b) for a,b,x,y in queries]
    print('FACTORED_RHS_PLAN',len(basis),len(rows),len(free),len(matter),len(tensor),len(keys),incidences,flush=True)
    checkpoint=Path('factor-checkpoints').resolve()
    checkpoint.mkdir(exist_ok=False)
    payload=('\n'.join(inp)+'\n').encode()
    (checkpoint/'input.txt').write_bytes(payload)
    (checkpoint/'input.sha256').write_text(hashlib.sha256(payload).hexdigest()+'\n')
    env=dict(os.environ,F4_CHECKPOINT_DIR=str(checkpoint))
    try:
        with (checkpoint/'stdout.txt').open('wb') as out, (checkpoint/'stderr.txt').open('wb') as err:
            subprocess.run(['./eval-old','--factor'],input=payload,stdout=out,stderr=err,
                timeout=int(os.environ.get('F4_FACTOR_TIMEOUT','5400')),env=env,check=True)
    finally:
        print((checkpoint/'stderr.txt').read_text(),flush=True)
    z=subprocess.CompletedProcess([],0,(checkpoint/'stdout.txt').read_text(),(checkpoint/'stderr.txt').read_text())
    # Verify every completed additive block in independent Python rational arithmetic.
    lines=[s.split() for s in z.stderr.splitlines() if s.startswith('BLOCK_COMPLETE ')]
    blocks=sorted(checkpoint.glob('block-*.txt'))
    assert len(lines)==len(blocks) and len({s[1] for s in lines})==len(lines)
    assert {s[1] for s in lines}=={p.stem.removeprefix('block-') for p in blocks}
    sums=[[F(0)]*5 for _ in range(len(keys)+len(free))]
    for p in blocks:
        content=p.read_text().splitlines()
        label,count=content[0].split()
        assert label==p.stem.removeprefix('block-') and int(count)==len(sums)==len(content)-1
        for i,line in enumerate(content[1:]):
            v=list(map(F,line.split()));assert len(v)==5
            for k in range(5):sums[i][k]+=v[k]
    assert sums==[list(map(F,line.split())) for line in z.stdout.splitlines()]
    (checkpoint/'complete-sum.json').write_text(json.dumps({'blocks':len(blocks),'query_count':len(sums),
        'exact_sum_checks':5*len(sums),'input_sha256':hashlib.sha256(payload).hexdigest(),
        'block_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in blocks}},indent=2)+'\n')
    print(z.stderr,flush=True)
    assert 'FACTOR_HIGHEST' in z.stderr and 'FACTOR_QUERIES' in z.stderr
    vals=[tuple(map(F,s.split())) for s in z.stdout.splitlines()]
    assert len(vals)==len(keys)+len(free) and all(len(v)==5 for v in vals)
    old=dict(zip(keys,vals[:len(keys)]))
    values=[m.sum_row(z,old) for z in rr]
    assert values==vals[len(keys):]
    rhs=ward.reconstruct(basis,rows,piv,free,expansions,values)
    return rhs,{},{
        'method':'whole_highest_ghost_factor_transport',
        'standard_source_words':len(basis),'ward_predecessor_counts':counts,
        'ward_equations':len(rows),'ward_rank':len(piv),'literal_evaluation_words':len(free),
        'original_ordered_rows':len(matter),'exact_ward_coefficient_checks':5*len(rows),
        'direct_forward_coefficient_checks':5*len(free),
        'old_word_terms':incidences,'literal_forward_queries':len(free),
        'factored_old_queries':len(keys),'factor_expansion_replay_words':incidences,
        'factor_values':[[list(k),list(map(str,old[k]))] for k in keys],
        'generator_words':queries,'generator_values':[[str(v) for v in z] for z in values],
        'transport_receipt':z.stderr}

def control(packet,archive,work,label):
    import ACTUAL_TYPE_MATTER as m
    from rebuild import TYPES
    from shutil import copytree
    packet=packet.resolve();archive=archive.resolve();work=work.resolve()
    prior=json.loads((packet/'old-evaluation-receipt.json').read_text());olddata=m.kernel()
    assert m.sha256(olddata).hexdigest()==prior['kernel_sha256']
    assert set(prior['inputs'])==set(TYPES)
    for t,pins in prior['inputs'].items():
        assert m.digest(packet/'exact'/t)==pins['ghost_sha256']==TYPES[t]['sha256']
        assert m.digest(packet/'qx'/t)==pins['scalar_sha256']
    paths=[]
    for p in sorted(archive.rglob('type-matter-receipt.json')):
        a=json.loads(p.read_text())
        if a['status']=='complete_exact_type_system' and ''.join(map(str,a['terminal']))==label:paths.append(p)
    assert len(paths)==1
    a=json.loads(paths[0].read_text())
    work.mkdir(parents=True,exist_ok=False)
    os.chdir(work);Path('kernel.txt').write_bytes(olddata)
    Path('full.txt').write_bytes((m.OLD/'full.txt').read_bytes())
    for d in ('exact','qx'):copytree(packet/d,work/d)
    m.run(sys.executable,m.OLD/'prepare.py')
    m.run('g++','-O3','-std=c++17','-I',m.OLD,m.HERE/'matter_factor_evaluator_routes.cpp','-lgmpxx','-lgmp','-o','eval-old')
    tensor={(tuple(u),tuple(v)):F(z) for u,v,z in a['ghost']['tensor']}
    t=tuple(-v for v in a['terminal']);matter=sorted(m.all_matter(t))
    assert len(matter)==a['literal_matter_rows']
    rhs,_,info=compute(m,t,matter,tensor)
    archived=[tuple(map(F,v)) for v in a['actual_rhs']]
    assert rhs==archived
    result={'terminal':a['terminal'],'original_rhs_comparisons':5*len(rhs),
            'archived_receipt_sha256':m.digest(paths[0]),'factor':info,'passed':True,'score_credit':0}
    Path('factor-control.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='factor'},indent=2),flush=True)
if __name__=='__main__':
    sys.set_int_max_str_digits(0)
    p=argparse.ArgumentParser();p.add_argument('--packet',type=Path,required=True)
    p.add_argument('--archive',type=Path,required=True);p.add_argument('--work',type=Path,required=True)
    p.add_argument('--label',required=True);a=p.parse_args()
    control(a.packet,a.archive,a.work,a.label)
