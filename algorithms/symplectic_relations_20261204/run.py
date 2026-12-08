#!/usr/bin/env python3
"""Construct the complete Sp3 panel quotient using exact Pfaffian identities."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
FORMAL=ROOT/'algorithms/primitive_search_continuation_20261204'


def run(work):
    work=work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    assert not any(work.iterdir()), 'A complete run starts in an empty task directory.'
    start,cpu=time.monotonic_ns(),time.process_time_ns()
    stages=[]
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    sources=[HERE/p for p in ('run.py','pfaffian.py','generate.py','generate_blocks.py')]
    sources += [FORMAL/p for p in ('build_formal.py','formal_ranks.py','identity_quotient.py')]
    pins={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}
    def stage(name,arguments):
        t=time.monotonic_ns()
        with (work/(name+'.log')).open('w') as log:
            completed=subprocess.run([sys.executable,'-B']+list(map(str,arguments)),env=env,stdout=log,stderr=subprocess.STDOUT)
        stages.append(dict(name=name,exit_code=completed.returncode,elapsed_ns=time.monotonic_ns()-t,
                           command=[sys.executable,'-B']+list(map(str,arguments))))
        (work/'progress.json').write_text(json.dumps(stages,indent=2)+'\n')
        print(json.dumps(stages[-1]),flush=True)
        if completed.returncode:
            raise RuntimeError(f'Failed stage {name}; complete log retained.')
    stage('formal',[FORMAL/'build_formal.py','--weight',3,3,5,0,0,'--rank',3,'--lengths',8,9,10,'--output',work/'formal'])
    stage('formal-ranks',[FORMAL/'formal_ranks.py','--lengths',8,9,'--work',work/'formal'])
    for length in (8,9,10):
        stage(f'identities-{length}',[HERE/'generate_blocks.py','--length',length,'--out',work/f'identities-{length}.json.gz'])
    stage('complete-quotient',[FORMAL/'identity_quotient.py','--work',work/'formal','--centre',9,'--rank',3,
                             '--middle-pfaffian',work/'identities-9.json.gz','--target-pfaffian',work/'identities-10.json.gz',
                             '--output',work/'quotient'])
    assert pins=={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}, 'Source changed during run.'
    children=resource.getrusage(resource.RUSAGE_CHILDREN)
    receipt=dict(passed=True,scope='Complete native classical quotient construction; independent verification is a separate mandatory stage.',
                 group='Sp3',weight=[3,3,5,0,0],lengths=[8,9,10],source_pins=pins,stages=stages,
                 wall_ns=time.monotonic_ns()-start,self_cpu_ns=time.process_time_ns()-cpu,
                 child_cpu_seconds=children.ru_utime+children.ru_stime,
                 child_peak_rss_kib=children.ru_maxrss,aggregate_memory_measured=False,
                 timing_kind='development, not an acceptance performance comparison')
    (work/'execution.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt),flush=True)
    return receipt


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work',type=Path,required=True)
    args=p.parse_args()
    run(args.work)
