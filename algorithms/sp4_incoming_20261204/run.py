#!/usr/bin/env python3
"""Checkpoint the complete native incoming classical complex of the Sp4 parent."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import pickle
import resource
import sys
import time

ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'algorithms/native_solver_20261204'))
import sp3_native as native

WEIGHT=(0,0,8,3,3)

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def save(path,payload):
    temporary=path.with_name(path.name+'.tmp')
    temporary.write_bytes(payload)
    temporary.replace(path)

def record(path,value):
    save(path,(json.dumps(value,sort_keys=True,indent=2)+'\n').encode())

def pins():
    return {str(p.relative_to(ROOT)):sha(p) for p in (Path(__file__).resolve(),HERE/'PLAN.json',Path(native.__file__))}

def load(work,length):
    path=work/f'formal-Y{length}.pkl.gz'
    receipt=json.loads(path.with_suffix('').with_suffix('.json').read_text())
    assert receipt['sha256']==sha(path) and receipt['source_pins']==pins()
    for entry in receipt['native_definition_inputs']:
        assert sha(ROOT/entry['path'])==entry['sha256']
    return pickle.loads(gzip.decompress(path.read_bytes()))

def formal(work,length):
    path=work/f'formal-Y{length}.pkl.gz'
    if path.exists():
        data=load(work,length)
        print(json.dumps({'retained':path.name,'cochains':len(data['rows'])}),flush=True)
        return
    started,cpu=time.monotonic_ns(),time.process_time_ns()
    by_degree,totals=native.highest_weights(WEIGHT,length)
    stable=native.dimensions(WEIGHT,length,length)
    assert {d:len(v) for d,v in by_degree.items()}==stable
    rows=[row for degree in sorted(by_degree) for row in by_degree[degree]]
    print(json.dumps({'stage':'complete_formal_basis','length':length,'dimensions':stable}),flush=True)
    images=[]
    for i,row in enumerate(rows):
        image=native.q(row)
        assert not native.q(image)
        images.append(image)
        if (i+1)%500==0:
            print(json.dumps({'stage':'Q0_and_nilpotence','length':length,'done':i+1,'total':len(rows)}),flush=True)
    save(path,gzip.compress(pickle.dumps(dict(weight=WEIGHT,length=length,rows=rows,images=images,totals=totals),protocol=5),mtime=0))
    receipt=dict(status='complete_universal_cochains_and_Q0',length=length,weight=WEIGHT,
        formal_dimensions=stable,finite_dimensions=native.dimensions(WEIGHT,length,4),
        rows=len(rows),source_terms=sum(map(len,rows)),image_terms=sum(map(len,images)),
        sha256=sha(path),source_pins=pins(),native_definition_inputs=native.source_inputs(),
        wall_ns=time.monotonic_ns()-started,cpu_ns=time.process_time_ns()-cpu,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,finite_rank_claim=False)
    record(work/f'formal-Y{length}.json',receipt)
    print(json.dumps({k:v for k,v in receipt.items() if k not in ('source_pins','native_definition_inputs')}),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--length',type=int,choices=(10,11,12),required=True)
    a=p.parse_args()
    a.work.mkdir(parents=True,exist_ok=True)
    resource.setrlimit(resource.RLIMIT_CPU,(900,910))
    resource.setrlimit(resource.RLIMIT_AS,(8589934592,8589934592))
    formal(a.work,a.length)
