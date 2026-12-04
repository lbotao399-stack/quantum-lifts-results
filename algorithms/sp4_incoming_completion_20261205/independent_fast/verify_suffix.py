#!/usr/bin/env python3
"""Complete independent native replay of the registered rows32--194.

The unchanged reference verifier supplies rows0--31 in a separately frozen
receipt. This worker reconstructs every source, full Q0 image and all400
functionals on the disjoint suffix. Caching changes no algebraic operation.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[name]='1'
import argparse,hashlib,json,resource,sys,time
from functools import lru_cache
from pathlib import Path
import native_cached as native
ROOT=native.ROOT
HERE=Path(__file__).resolve().parent
REFERENCE=ROOT/'algorithms/sp4_quantum_checkpoint_20261204'
sys.path.insert(0,str(REFERENCE))
import cartan_extension as registered
from cartan_normal_form import polynomial_normal_form
independent=native.independent;base=native.base;P=native.P
FIRST=32;TOTAL=195

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def write(path,data):
    raw=(json.dumps(data,sort_keys=True,separators=(',',':'))+'\n').encode()
    temporary=path.with_suffix(path.suffix+'.tmp');temporary.write_bytes(raw);temporary.replace(path)

class Cartan(independent.Cartan):
    def __init__(self,assignments):
        self.values=[]
        for point in assignments:
            colours=[]
            for signed_colour in range(12):
                sign=1 if signed_colour<6 else -1;entries={}
                for code,subset in enumerate(base.SUBSETS):
                    raw=point[code][signed_colour%6]
                    entry={monomial:sign*value%P for monomial,value in zip(independent.MONOMIALS,raw) if value}
                    assert all(len(monomial)%2==(len(subset)+1)%2 for monomial in entry)
                    entries[(0,0,subset)]=entry
                colours.append(entries)
            self.values.append(colours)
    @lru_cache(maxsize=60000)
    def word(self,word):
        result=[]
        for point in range(len(self.values)):
            product={():1}
            for trace in word:product=independent.exterior_multiply(product,self.trace(trace,point))
            result.append(product.get((0,1),0))
        return tuple(result)
    def polynomial(self,row):
        result=[0]*len(self.values);normalized=polynomial_normal_form(row,P)
        self.last_normal_form_terms=len(normalized)
        for word,coefficient in normalized.items():
            for point,value in enumerate(self.word(word)):result[point]+=coefficient*value
        return [v%P for v in result]

def validate(source):
    plan=registered.load_plan();data=json.loads(source.read_text());partial=json.loads((REFERENCE/'cartan-normalized-verification-plan.json').read_text())
    assert data['pins']==registered.pins(plan)
    assert sha(REFERENCE/'verify_lower_bound_normalized.py')==partial['verifier_sha256']
    for field,path in [('normal_form_sha256','cartan_normal_form.py'),('normal_form_proof_sha256','CARTAN_NORMAL_FORM_PROOF.md'),('normal_form_controls_sha256','cartan-normal-form-controls.json')]:assert partial[field]==sha(REFERENCE/path)
    assert json.loads((REFERENCE/'cartan-normal-form-controls.json').read_text())['passed']
    assert sha(source)==partial['source_sha256']
    assert data['goal']==196 and not data['complete_goal'] and len(data['rows'])==len(data['selected_recipes'])==TOTAL
    assert data['prime']==P and tuple(data['weight'])==(0,0,8,3,3) and data['length']==12
    assert data['image_buckets']==384 and data['cartan_points']==16
    assert data['cartan_assignments']==registered.points(plan)
    assert all(len(row)==400 and all(type(x) is int and 0<=x<P for x in row) for row in data['rows'])
    cols=data['minor']['columns'];assert len(cols)==len(set(cols))==TOTAL and all(0<=i<400 for i in cols)
    controls=json.loads((HERE/'arithmetic-controls.json').read_text());assert controls['passed']
    assert controls['code_sha256']['native_cached.py']==sha(native.__file__)
    assert controls['source_sha256']==sha(source)
    pins={'source_sha256':sha(source),'verifier_sha256':sha(__file__),'native_cached_sha256':sha(native.__file__),'arithmetic_controls_sha256':sha(HERE/'arithmetic-controls.json'),'reference_verifier_sha256':sha(REFERENCE/'verify_lower_bound_normalized.py'),'reference_partial_plan_sha256':sha(REFERENCE/'cartan-normalized-verification-plan.json'),'native_definition_inputs':base.native_input.native.source_inputs(),'native_pins':base.native_input.pins(),'registered_source_pins':registered.pins(plan),'normal_form_sha256':sha(REFERENCE/'cartan_normal_form.py')}
    return data,pins

def run(source,out,soft_cpu):
    start=time.process_time_ns();wall=time.monotonic_ns();data,pins=validate(source)
    if out.exists():
        result=json.loads(out.read_text());assert result['pins']==pins
    else:
        result={'schema':'independent-Sp4-native-cached-suffix-v1','first_row':FIRST,'last_row_exclusive':TOTAL,'pins':pins,'passed':False,'rows':[],'runs':[],'completed_rows_sha256':hashlib.sha256(b'[]').hexdigest(),'scope':'Complete native suffix only; final195-rank conclusion needs the unchanged prefix and aggregation.'}
    prefix=json.dumps(result['rows'],sort_keys=True,separators=(',',':')).encode();assert hashlib.sha256(prefix).hexdigest()==result['completed_rows_sha256']
    for index,row in enumerate(result['rows'],FIRST):
        assert row['index']==index and row['recipe']==data['selected_recipes'][index] and row['complete_row_identical']
    assert len(result['rows'])<=TOTAL-FIRST
    cartan=Cartan(data['cartan_assignments']);assert independent.exterior_controls()==16
    for index in range(FIRST+len(result['rows']),TOTAL):
        if time.process_time_ns()-start>=soft_cpu*10**9:break
        recipe=data['selected_recipes'][index];assert recipe['pattern'] in (0,1,2) and len(recipe['letters'])==12
        letters=tuple((0,0,base.SUBSETS[code]) for code in recipe['letters']);assert tuple(sum(i in theta for a,b,theta in letters) for i in range(3))==(8,3,3)
        source_row=native.project(independent.pfaffian(letters,recipe['pattern']));image=native.q(source_row)
        assert len(source_row)==recipe['source_terms'] and len(image)==recipe['image_terms']
        features=[0]*384
        for word,coefficient in image.items():
            slot,sign=base.functional(word);features[slot]+=sign*coefficient
        values=[x%P for x in features]+cartan.polynomial(source_row)
        assert values==data['rows'][index],index
        result['rows'].append({'index':index,'recipe':recipe,'source_terms':len(source_row),'image_terms':len(image),'source_polynomial_sha256':independent.polynomial_digest(source_row),'image_polynomial_sha256':independent.polynomial_digest(image),'complete_row_identical':True,'Cartan_normal_form_terms':cartan.last_normal_form_terms})
        prefix=json.dumps(result['rows'],sort_keys=True,separators=(',',':')).encode();result['completed_rows_sha256']=hashlib.sha256(prefix).hexdigest();write(out,result)
        if (index+1)%5==0 or index+1==TOTAL:print(json.dumps({'stage':'cached_independent_suffix','last_verified_row':index,'suffix_rows':len(result['rows']),'CPU_seconds':(time.process_time_ns()-start)/1e9,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}),flush=True)
    result['passed']=len(result['rows'])==TOTAL-FIRST
    result['runs'].append({'cpu_ns':time.process_time_ns()-start,'wall_ns':time.monotonic_ns()-wall,'rows_at_end':len(result['rows']),'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'cache_counts':native.cache_counts()});write(out,result)
    print(json.dumps({'suffix_complete':result['passed'],'verified_rows':len(result['rows'])}),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,default=REFERENCE/'extended-rank.json');p.add_argument('--out',type=Path,default=HERE/'suffix-review.json');p.add_argument('--soft-cpu',type=int,default=500);a=p.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU,(600,610));resource.setrlimit(resource.RLIMIT_AS,(3*1024**3,3*1024**3))
    run(a.source,a.out,a.soft_cpu)
