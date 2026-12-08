#!/usr/bin/env python3
"""Bounded independent replay of one prospectively frozen disjoint row range."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[name]='1'
import argparse,hashlib,json,resource,time
from pathlib import Path
import verify_suffix as shared
HERE=Path(__file__).resolve().parent
PLAN=HERE/'PARALLEL_PLAN.json'

def run(range_id,soft_cpu):
    started=time.process_time_ns();wall=time.monotonic_ns()
    plan=json.loads(PLAN.read_text());entry=plan['ranges'][range_id]
    assert entry['id']==range_id and plan['range_verifier_sha256']==shared.sha(__file__)
    assert plan['cached_native_sha256']==shared.sha(shared.native.__file__)
    assert plan['shared_verifier_sha256']==shared.sha(shared.__file__)
    assert plan['serial_suffix_sha256']==shared.sha(HERE/'suffix-review.json')
    assert plan['unchanged_reference_sha256']==shared.sha(HERE/'reference-prefix.json')
    source=shared.REFERENCE/'extended-rank.json';data,native_pins=shared.validate(source)
    assert shared.sha(source)==plan['source_sha256']
    first,last=entry['first_row'],entry['last_row_exclusive']
    out=HERE/entry['output']
    pins={'native_workflow':native_pins,'parallel_plan_sha256':shared.sha(PLAN),'range_verifier_sha256':shared.sha(__file__),'range':[first,last]}
    if out.exists():
        result=json.loads(out.read_text());assert result['pins']==pins
    else:
        result={'schema':'Sp4-independent-complete-range-v1','range_id':range_id,'first_row':first,'last_row_exclusive':last,'pins':pins,'rows':[],'runs':[],'passed':False,'completed_rows_sha256':hashlib.sha256(b'[]').hexdigest()}
    assert result['completed_rows_sha256']==hashlib.sha256(json.dumps(result['rows'],sort_keys=True,separators=(',',':')).encode()).hexdigest()
    assert len(result['rows'])<=last-first
    for i,row in enumerate(result['rows'],first):
        assert row['index']==i and row['recipe']==data['selected_recipes'][i] and row['complete_row_identical']
    if result['passed']:
        assert len(result['rows'])==last-first;print(json.dumps({'retained_complete_range':range_id}),flush=True);return
    assert shared.independent.exterior_controls()==16
    cartan=shared.Cartan(data['cartan_assignments'])
    for index in range(first+len(result['rows']),last):
        if time.process_time_ns()-started>=soft_cpu*10**9:break
        recipe=data['selected_recipes'][index]
        assert recipe['pattern'] in (0,1,2) and len(recipe['letters'])==12 and all(type(x) is int and 0<=x<7 for x in recipe['letters'])
        letters=tuple((0,0,shared.base.SUBSETS[x]) for x in recipe['letters'])
        assert tuple(sum(i in theta for a,b,theta in letters) for i in range(3))==(8,3,3)
        original=shared.native.project(shared.independent.pfaffian(letters,recipe['pattern']))
        image=shared.native.q(original)
        assert len(original)==recipe['source_terms'] and len(image)==recipe['image_terms']
        features=[0]*384
        for word,coefficient in image.items():
            slot,sign=shared.base.functional(word);features[slot]+=sign*coefficient
        values=[x%shared.P for x in features]+cartan.polynomial(original)
        assert values==data['rows'][index],index
        result['rows'].append({'index':index,'recipe':recipe,'source_terms':len(original),'image_terms':len(image),'source_polynomial_sha256':shared.independent.polynomial_digest(original),'image_polynomial_sha256':shared.independent.polynomial_digest(image),'complete_row_identical':True,'Cartan_normal_form_terms':cartan.last_normal_form_terms})
        result['completed_rows_sha256']=hashlib.sha256(json.dumps(result['rows'],sort_keys=True,separators=(',',':')).encode()).hexdigest();shared.write(out,result)
        if len(result['rows'])%5==0 or index+1==last:
            print(json.dumps({'range_id':range_id,'done':len(result['rows']),'required':last-first,'last_index':index,'CPU_seconds':(time.process_time_ns()-started)/1e9,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}),flush=True)
    result['passed']=len(result['rows'])==last-first
    result['runs'].append({'cpu_ns':time.process_time_ns()-started,'wall_ns':time.monotonic_ns()-wall,'rows_at_end':len(result['rows']),'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'CPU_affinity':sorted(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else None,'cache_counts':shared.native.cache_counts()})
    shared.write(out,result)
    print(json.dumps({'range_id':range_id,'passed':result['passed'],'rows':len(result['rows'])}),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--range-id',type=int,choices=(0,1,2),required=True);p.add_argument('--soft-cpu',type=int,default=500);a=p.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU,(600,610));resource.setrlimit(resource.RLIMIT_AS,(3*1024**3,3*1024**3))
    run(a.range_id,a.soft_cpu)
