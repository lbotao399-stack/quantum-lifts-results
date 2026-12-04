#!/usr/bin/env python3
"""Complete polynomial comparison with unchanged independent tuple operations."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import argparse,json,resource,time,hashlib
from pathlib import Path
import native_cached as new
from sp3_verify import q_literal
from project_parent_highest_weight import apply as original_flavour

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def run(output):
    start=time.process_time_ns();data=json.loads((new.ROOT/'algorithms/sp4_quantum_checkpoint_20261204/extended-rank.json').read_text())
    indices=[]
    for pattern in (0,1,2):indices.append(next(i for i,r in enumerate(data['selected_recipes']) if r['pattern']==pattern))
    checks=[]
    for index in indices:
        r=data['selected_recipes'][index];letters=tuple((0,0,new.base.SUBSETS[i]) for i in r['letters'])
        raw=new.independent.pfaffian(letters,r['pattern'])
        t=time.process_time_ns();source=new.project(raw);image=new.q(source);fast=time.process_time_ns()-t
        t=time.process_time_ns();oldsource=new.base.project(raw);oldimage=new.base.reduce(new.base.native_input.native.q(oldsource));slow=time.process_time_ns()-t
        assert source==oldsource and image==oldimage
        assert new.base.reduce(q_literal(source))==image
        for i,j in ((0,1),(1,0),(0,2),(2,0),(1,2),(2,1)):
            assert new.flavour(raw,i,j)==original_flavour(raw,i,j)
        for word in source.keys()|image.keys():assert new.canonical(word)==new.original_canonical(word)
        checks.append({'index':index,'pattern':r['pattern'],'source_terms':len(source),'image_terms':len(image),'complete_coefficients_identical':True,'source_polynomial_sha256':new.independent.polynomial_digest(source),'image_polynomial_sha256':new.independent.polynomial_digest(image),'cached_arithmetic_cpu_ns':fast,'unchanged_arithmetic_cpu_ns':slow})
        print(json.dumps(checks[-1]),flush=True)
    result={'schema':'Sp4-independent-native-cache-controls-v1','passed':True,'checks':checks,'complete_coefficient_comparisons':sum(x['source_terms']+x['image_terms'] for x in checks),'unchanged_literal_Q0_also_checked':True,'all_six_flavour_word_actions_checked':True,'all_source_and_image_canonical_words_checked':True,'code_sha256':{'native_cached.py':sha(new.__file__),'check_arithmetic.py':sha(__file__)},'source_sha256':sha(new.ROOT/'algorithms/sp4_quantum_checkpoint_20261204/extended-rank.json'),'cpu_ns':time.process_time_ns()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'cache_counts':new.cache_counts(),'score_or_benchmark_speedup_claim':False}
    output.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(json.dumps({'passed':True,'checked':result['complete_coefficient_comparisons']}),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU,(600,610));resource.setrlimit(resource.RLIMIT_AS,(3*1024**3,3*1024**3))
    run(a.out)
