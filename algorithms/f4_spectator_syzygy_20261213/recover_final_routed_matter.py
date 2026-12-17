"""Recover failed columns with a shared exact native Ward presentation and routed factor transport."""
import argparse,json,os,sys,subprocess
from pathlib import Path
from fractions import Fraction as F
from shutil import copytree
import ACTUAL_TYPE_MATTER as m
import matter_rhs_factor_routes as factor
import ward_sparse_native as sparse
from generalized_matter_affine import echelon
sys.set_int_max_str_digits(0)
WANTED={'1014':(12954,3,100),'2004':(42231,3,113),'0104':(68584,1,118),'0006':(108574,2,37)}
def main():
    p=argparse.ArgumentParser()
    for k in ('packet','ghost-cert','work'):
        p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--label',choices=WANTED,required=True)
    p.add_argument('--column',type=int,required=True)
    a=p.parse_args()
    target=tuple(map(int,a.label));j=a.column
    pairs,ng,ns=WANTED[a.label]
    assert (a.label,j) in {('1014',2),('2004',0),('2004',1),('2004',2),('0104',0),('0006',0),('0006',1)}
    cache=a.cache.resolve()
    packet=a.packet.resolve();work=a.work.resolve()
    cert=m.load_ghost_record(a.ghost_cert,target)
    assert cert['kernel_dim']==ng and cert['scalar_copies']==ns
    raw=subprocess.check_output(['node',str(m.HERE/'full_ghost_weight_transport.js'),a.label,'--tensor'],text=True)
    transport=json.loads(raw)['records'][0]
    assert transport['label']==a.label and transport['columns']==ng and transport['pair_words']==pairs
    assert transport['all_literal_residuals_zero'] and transport['all_archived_seed_columns_equal']
    archived=json.loads((m.HERE/'full-ghost-weight-transport-receipt.json').read_text())
    expected=next(x for x in archived['records'] if x['label']==a.label)
    assert {k:v for k,v in transport.items() if k!='literal_tensors'}==expected
    tensor={(tuple(u),tuple(v)):F(x) for u,v,x in transport['literal_tensors'][j]}
    assert len(tensor)==transport['nonzero_tensor_terms'][j]
    low=m.word(m.c.low[4,0]);seed={}
    for (u,v),x in tensor.items():m.add(seed,m.mask(v),x*m.wedge_metric(low,u))
    assert seed=={int(k):F(v[j]) for k,v in cert['seed_rows'].items() if F(v[j])}
    assert all(tensor.get((v,u),0)==x for (u,v),x in tensor.items())
    ghost={'column':j,'complete_columns':ng,'literal_pair_words':pairs,
           'nonzero_tensor_words':len(tensor),'seed_entries':len(seed),'tensor':transport['literal_tensors'][j]}
    prior=json.loads((packet/'old-evaluation-receipt.json').read_text())
    olddata=m.kernel()
    from rebuild import TYPES
    assert m.sha256(olddata).hexdigest()==prior['kernel_sha256']
    assert set(prior['inputs'])==set(TYPES)
    for k,pins in prior['inputs'].items():
        assert m.digest(packet/'exact'/k)==pins['ghost_sha256']==TYPES[k]['sha256']
        assert m.digest(packet/'qx'/k)==pins['scalar_sha256']
    t=tuple(-x for x in target)
    matter=sorted(m.all_matter(t));nm=len(matter);assert nm==len(set(matter)) and nm>0
    work.mkdir(parents=True,exist_ok=False);os.chdir(work)
    Path('kernel.txt').write_bytes(olddata)
    Path('full.txt').write_bytes((m.OLD/'full.txt').read_bytes())
    for k in ('exact','qx'):copytree(packet/k,work/k)
    m.run(sys.executable,m.OLD/'prepare.py')
    m.run('g++','-O3','-std=c++17','-I',m.OLD,m.HERE/'matter_factor_evaluator_routes.cpp','-lgmpxx','-lgmp','-o','eval-old')
    sparse.install(m,cache)
    original=m.run
    def diagnostic(*args,**kw):
        try:return original(*args,**kw)
        except subprocess.CalledProcessError as e:
            Path('evaluator-failure.txt').write_text(str(e)+'\n'+str(e.stderr))
            print(e.stderr,file=sys.stderr,flush=True);raise
    m.run=diagnostic
    print('BEGIN_COMPLETE_RHS',a.label,j,nm,flush=True)
    rhs,values,info=factor.compute(m,t,matter,tensor)
    assert len(rhs)==nm and all(len(v)==5 for v in rhs)
    assert info['original_ordered_rows']==nm
    assert info['literal_evaluation_words']==info['standard_source_words']-info['ward_rank']
    assert info['direct_forward_coefficient_checks']==5*info['literal_evaluation_words']
    assert info['exact_ward_coefficient_checks']==5*info['ward_equations']
    rec={'scope':'complete literal native matter RHS for one canceled ghost column',
         'score_credit':0,'terminal':list(target),'kernel_sha256':prior['kernel_sha256'],
         'ghost':ghost,'literal_matter_rows':nm,'actual_rhs':[list(map(str,v)) for v in rhs],
         'ward_rhs':info,'distinct_old_words':len(values),'old_word_terms':info['old_word_terms'],
         'literal_forward_queries':info['literal_forward_queries'],'old_word_values':[],
         'status':'rhs_complete_before_scalar_inventory'}
    def save():Path('type-matter-receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
    save();print('RHS_COMPLETE',a.label,j,5*nm,flush=True)
    basis=sorted(m.triples(t));N=len(basis);assert len(set(basis))==N>=ns
    counts=[]
    for e in m.data['raising']:
        q=m.minus(t,m.weights[e]);pred=list(m.triples(q))
        counts.append([m.raw_triple_count(q),len(pred)])
    rec.update(status='actual_rhs_assembled',scalar_raw_ordered_words=m.raw_triple_count(t),
               scalar_standard_words=N,ward_source_counts=counts,ward_rank=N-ns,
               independent_split_rows=2704,polynomial_row_checks=sum(x[1] for x in counts)+nm)
    # Expected Ward rank from certified multiplicity, checked independently in affine job.
    save();print('SCALAR_INVENTORY',N,N-ns,counts,flush=True)
if __name__=='__main__':main()
