#!/usr/bin/env python3
"""Construct a complete native finite-rank identity basis from pinned Pfaffians.

Features are integer linear functionals, used solely for independence lower
bounds. Full source and image polynomials are retained in scratch checkpoints.
A saturated character dimension proves completeness of the selected sources.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import argparse, gzip, hashlib, json, pickle, random, resource, sys, time
from collections import Counter
from functools import lru_cache
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'algorithms/sp4_incoming_20261204'))
import packed_rank as engine
from flint import nmod_mat
P=engine.PRIME
SOURCE_BUCKETS=512
SOURCE_DOMAIN=b'sp4-complete-identity-source-20261205\0'

@lru_cache(maxsize=160000)
def source_feature(word):
    payload=bytes([len(word)])+b''.join(bytes([len(t)])+t for t in word)
    digest=hashlib.sha256(SOURCE_DOMAIN+payload).digest()
    return int.from_bytes(digest[:8],'big')%SOURCE_BUCKETS, 1 if digest[8]&1 else -1

def source_values(row):
    result=[0]*SOURCE_BUCKETS
    for w,c in row.items():
        i,s=source_feature(w);result[i]+=s*c
    return [x%P for x in result]

def atomic(path,data):
    tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_bytes(data);tmp.replace(path)

def run(work,length,soft_cpu):
    cpu=time.process_time_ns();wall=time.monotonic_ns()
    work.mkdir(parents=True,exist_ok=True)
    output=work/f'complete-identity-Y{length}.json'
    checkpoint=work/f'complete-identity-Y{length}.pkl.gz'
    need={10:16,11:132,12:311}[length]
    code=engine.original.sha(__file__)
    if checkpoint.exists():
        state=pickle.loads(gzip.decompress(checkpoint.read_bytes()))
        assert state['source_sha256']==code and state['native_pins']==engine.original.pins()
    else:
        state={'schema':'complete-native-Sp4-identity-basis-v1','length':length,'weight':engine.WEIGHT,
               'prime':P,'dimension':need,'source_sha256':code,'native_pins':engine.original.pins(),
               'source_feature_domain':SOURCE_DOMAIN.hex(),'source_buckets':SOURCE_BUCKETS,
               'recipes':[],'source_values':[],'image_values':[],'sources':[],'images':[],
               'inherited_index':0,'random_attempts':0,'runs':[],'rng_state':None}
    source_space=engine.original.RowSpace(P);image_space=engine.original.RowSpace(P)
    for s,q in zip(state['source_values'],state['image_values']):
        assert source_space.add({i:x for i,x in enumerate(s) if x})
        image_space.add({i:x for i,x in enumerate(q) if x})
    inherited=[]
    prior=work.parent/'sp4_incoming_work'/f'packed-rank-Y{length}.json'
    if prior.exists():inherited=json.loads(prior.read_text())['selected_recipes']
    bank=work.parent/'sp4_incoming_work'/f'pfaffian-identities-Y{length}-checkpoint.pkl.gz'
    if bank.exists():
        old=pickle.loads(gzip.decompress(bank.read_bytes()))
        for key in sorted(old['blocks']):
            for r in old['blocks'][key]['recipes']:
                inherited.append({'letters':[engine.INDEX[tuple(s)] for a,b,s in r['letters']],'pattern':r['pattern']})
    contents=[tuple(engine.INDEX[s] for a,b,s in c) for c in engine.original.native.contents(engine.WEIGHT,length)]
    rng=random.Random(202612050001+length)
    if state['rng_state'] is not None:r=state['rng_state'];rng.setstate((r[0],tuple(r[1]),r[2]))
    patterns=len(engine.original.patterns(4,length))
    def save():
        state['rng_state']=rng.getstate()
        atomic(checkpoint,gzip.compress(pickle.dumps(state,protocol=5),mtime=0))
        report={k:v for k,v in state.items() if k not in ('sources','images')}
        report['source_rank']=len(source_space.pivots);report['image_rank_lower_bound']=len(image_space.pivots)
        report['complete_source']=len(state['recipes'])==need
        columns=source_space.pivots
        report['source_minor']={'columns':columns,'determinant':int(nmod_mat([[row[j] for j in columns] for row in state['source_values']],P).det())}
        assert report['source_minor']['determinant']
        atomic(output,(json.dumps(report,sort_keys=True,separators=(',',':'))+'\n').encode())
    while len(state['recipes'])<need and (time.process_time_ns()-cpu)<soft_cpu*10**9:
        if state['inherited_index']<len(inherited):
            r=inherited[state['inherited_index']];state['inherited_index']+=1
            letters=r['letters'];pattern=r['pattern'];origin={'inherited_index':state['inherited_index']-1}
        else:
            n=state['random_attempts'];state['random_attempts']+=1
            letters=list(contents[n%len(contents)]);rng.shuffle(letters)
            pattern=(n//len(contents))%patterns;origin={'random_attempt':n}
        source=engine.highest(engine.pfaffian(letters,pattern));values=source_values(source)
        if source_space.add({i:x for i,x in enumerate(values) if x}):
            image=engine.q(source);assert not engine.q(image)
            q_values=engine.full_features(image);image_space.add({i:x for i,x in enumerate(q_values) if x})
            state['recipes'].append({'letters':list(letters),'pattern':pattern,**origin})
            state['sources'].append(source);state['images'].append(image)
            state['source_values'].append(values);state['image_values'].append(q_values)
            if len(state['recipes'])%10==0 or len(state['recipes'])==need:
                print(json.dumps({'length':length,'sources':len(state['recipes']),'needed':need,'image_rank':len(image_space.pivots),'random_attempts':state['random_attempts'],'cpu_seconds':(time.process_time_ns()-cpu)/10**9}),flush=True)
                save()
        if (state['inherited_index']+state['random_attempts'])%100==0:save()
    state['runs'].append({'cpu_ns':time.process_time_ns()-cpu,'wall_ns':time.monotonic_ns()-wall,'source_rank':len(state['recipes']),'image_rank_lower_bound':len(image_space.pivots),'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss})
    save()
    print(json.dumps(state['runs'][-1]),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--work',type=Path,required=True);p.add_argument('--length',type=int,choices=(10,11,12),required=True);p.add_argument('--soft-cpu',type=int,default=500);a=p.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU,(600,610));resource.setrlimit(resource.RLIMIT_AS,(3*1024**3,3*1024**3))
    run(a.work,a.length,a.soft_cpu)
