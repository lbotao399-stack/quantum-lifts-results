"""Resume only the failed 1015 old RHS using the exact whole ghost tensor.
The previous left-system receipt is preserved. All 8438 ordered rows and
all five old columns are reconstructed; no matter membership is asserted.
"""
import argparse,json,os,sys,subprocess
from pathlib import Path
from fractions import Fraction as F
from shutil import copytree
import ACTUAL_TYPE_MATTER as m
import ACTUAL_MULTI_TYPE_MATTER as multi
import paired_ghost_gram as gram
import matter_rhs_factor as factor

def main():
    sys.set_int_max_str_digits(0)
    p=argparse.ArgumentParser()
    for k in ('previous','packet','ghost-cert','work'):
        p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    oldpath=a.previous.resolve()
    packet=a.packet.resolve(); work=a.work.resolve()
    old=json.loads(oldpath.read_text())
    t=(1,0,1,5)
    assert old['status']=='left_complete' and tuple(old['terminal'])==t
    assert old['scalar_standard_words']==15511 and old['ward_rank']==15495
    assert old['literal_matter_rows']==8438 and old['independent_split_rows']==2704
    assert old['ghost']['column']==0 and old['ghost']['complete_columns']==1
    cert=m.load_ghost_record(a.ghost_cert,t)
    assert cert['kernel_dim']==1 and cert['scalar_copies']==16
    T={(tuple(u),tuple(v)):F(x) for u,v,x in old['ghost']['tensor']}
    [(U,info)]=multi.full_ghost(t,cert,280)
    assert T==U and len(T)==208
    G=gram.calculate(t,[T])
    assert G['complete_gram']==[['1575/2']]
    work.mkdir(parents=True,exist_ok=False)
    (work/'ghost-gram.json').write_text(json.dumps(G,indent=2)+'\n')
    prior=json.loads((packet/'old-evaluation-receipt.json').read_text())
    olddata=m.kernel()
    assert m.sha256(olddata).hexdigest()==prior['kernel_sha256']==old['kernel_sha256']
    from rebuild import TYPES
    assert set(prior['inputs'])==set(TYPES)
    for k,pins in prior['inputs'].items():
        assert m.digest(packet/'exact'/k)==pins['ghost_sha256']==TYPES[k]['sha256']
        assert m.digest(packet/'qx'/k)==pins['scalar_sha256']
    old['recovered_left_sha256']=m.digest(oldpath)
    old['recovery_profile']='whole_highest_ghost_factor_transport'
    os.chdir(work)
    Path('kernel.txt').write_bytes(olddata)
    Path('full.txt').write_bytes((m.OLD/'full.txt').read_bytes())
    for d in ('exact','qx'):copytree(packet/d,work/d)
    m.run(sys.executable,m.OLD/'prepare.py')
    m.run('g++','-O3','-std=c++17','-I',m.OLD,m.HERE/'matter_factor_evaluator.cpp',
          '-lgmpxx','-lgmp','-o','eval-old')
    target=tuple(-x for x in t)
    matter=sorted(m.all_matter(target))
    assert len(matter)==len(set(matter))==8438
    # Preserve diagnostic stderr on subprocess failure, instead of losing
    # the actual assertion or allocation error inside capture_output=True.
    original=m.run
    def diagnostic(*args,**kw):
        try:return original(*args,**kw)
        except subprocess.CalledProcessError as e:
            Path('evaluator-failure.txt').write_text(str(e)+'\n'+str(e.stderr))
            print(e.stderr,file=sys.stderr,flush=True)
            raise
    m.run=diagnostic
    rhs,values,info=factor.compute(m,target,matter,T)
    assert len(rhs)==8438 and all(len(v)==5 for v in rhs)
    assert info['literal_evaluation_words']==16
    assert info['standard_source_words']==2779 and info['ward_equations']==4989
    assert info['factor_expansion_replay_words']>0
    old.update(status='actual_rhs_assembled',actual_rhs=[list(map(str,v)) for v in rhs],
               ward_rhs=info,distinct_old_words=len(values),
               old_word_terms=info['old_word_terms'],
               literal_forward_queries=info['literal_forward_queries'],
               old_word_values=[])
    Path('type-matter-receipt.json').write_text(json.dumps(old,indent=2)+'\n')
    print('RECOVERED_1015_RHS',len(rhs),5*len(rhs),info['factored_old_queries'],flush=True)
if __name__=='__main__':main()
