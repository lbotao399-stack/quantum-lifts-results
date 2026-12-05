#!/usr/bin/env python3
"""Five alternating fresh-process pairs on two complete published matrix tasks."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time
import sparse_rank


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--pairs',type=int,default=5)
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    pins={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
          (Path(__file__),sparse_rank.HERE/'benchmark.py',sparse_rank.HERE/'sparse_rank.py',
           sparse_rank.HERE/'sparse_schur.cpp')}
    registration={'schema':'native-sparse-map-paired-timing-registration-v1',
                  'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
                  'pairs':args.pairs,'tasks':[['Sp3',8],['Sp4',10]],'pins':pins,
                  'scope':'Complete input decoding, formal rank and determinant certificates, independent original-minor verification, process startup and serialization. Existing input maps, not full discovery.',
                  'compiler':'One task-independent C++ build is recorded separately before fresh-process pairs.',
                  'ordering':'Per task: baseline,sparse in even pairs; sparse,baseline in odd pairs.',
                  'all_runs':[]}
    regpath=args.output/'CAMPAIGN.json'
    if regpath.exists():raise ValueError('Use a new campaign directory; timings are never silently overwritten.')
    def save():regpath.write_text(json.dumps(registration,indent=2)+'\n')
    save()
    build=args.output/'build';build.mkdir()
    before=resource.getrusage(resource.RUSAGE_CHILDREN)
    start=time.monotonic_ns();sparse_rank.executable(build)
    after=resource.getrusage(resource.RUSAGE_CHILDREN)
    registration['compiler_receipt']={'elapsed_ns':time.monotonic_ns()-start,
            'child_cpu_seconds':after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime}
    save()
    environment=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    for group,length in registration['tasks']:
        for pair in range(args.pairs):
            for mode in (['baseline','sparse'] if pair%2==0 else ['sparse','baseline']):
                stem=f'{group}-Y{length}-pair{pair+1}-{mode}'
                command=[sys.executable,str(sparse_rank.HERE/'benchmark.py'),'--group',group,
                         '--length',str(length),'--mode',mode,'--output',str(args.output/(stem+'.json')),
                         '--work',str(build),'--verify']
                before=resource.getrusage(resource.RUSAGE_CHILDREN);start=time.monotonic_ns()
                with (args.output/(stem+'.log')).open('w') as log:
                    completed=subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,env=environment)
                after=resource.getrusage(resource.RUSAGE_CHILDREN)
                receipt={'group':group,'length':length,'pair':pair+1,'mode':mode,
                         'exit_code':completed.returncode,'wall_ns':time.monotonic_ns()-start,
                         'process_tree_cpu_seconds':after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,
                         'receipt':stem+'.json','log':stem+'.log','command':command}
                registration['all_runs'].append(receipt);save();print(json.dumps(receipt),flush=True)
                if completed.returncode:raise RuntimeError('Retained failed campaign run: '+stem)
    assert pins=={name:hashlib.sha256((sparse_rank.HERE/name).read_bytes()).hexdigest() for name in pins}
    registration['completed']=True;save()


if __name__=='__main__':main()
