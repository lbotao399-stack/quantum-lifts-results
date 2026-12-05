#!/usr/bin/env python3
"""Rebuild every exact rank/minor on all five complete published native maps."""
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
TASKS=(('Sp3',8,1672),('Sp3',9,1198),('Sp4',10,6940),('Sp4',11,4687),('Sp4',12,937))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    if any(args.output.iterdir()):raise ValueError('Use an empty output directory.')
    pins={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
          (Path(__file__),HERE/'exact_rank.py',HERE/'exact_schur.cpp',HERE/'sparse_rank.py',HERE/'benchmark.py')}
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    build=args.output/'build';build.mkdir()
    result={'schema':'complete-native-rational-rank-replay-v1','source_pins':pins,
            'scope':'Five complete already-published native formal maps. No new class or score claim.',
            'expected_rank_role':'Regression comparisons only; no expected rank is passed to the solver.',
            'records':[]}
    receipt_path=args.output/'REPLAY.json'
    def save():receipt_path.write_text(json.dumps(result,indent=2)+'\n')
    save()
    for group,length,expected in TASKS:
        name=f'{group}-Y{length}'
        command=[sys.executable,str(HERE/'exact_rank.py'),'--group',group,'--length',str(length),
                 '--work',str(build),'--output',str(args.output/(name+'.json'))]
        before=resource.getrusage(resource.RUSAGE_CHILDREN);started=time.monotonic_ns()
        with (args.output/(name+'.log')).open('w') as log:
            completed=subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,env=env)
        after=resource.getrusage(resource.RUSAGE_CHILDREN)
        run={'task':name,'exit_code':completed.returncode,'wall_ns':time.monotonic_ns()-started,
             'process_tree_cpu_seconds':after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime,
             'command':command}
        result['records'].append(run);save()
        if completed.returncode:raise RuntimeError('Failed full-map replay: '+name)
        record=json.loads((args.output/(name+'.json')).read_text())
        assert record['completed'] and record['rank']==expected and record['dense_map_entries_initialized']==0
        run.update(exact_rank=record['rank'],source_rows=record['full_source_rows'],target_words=record['full_target_words'],
                   complete_nnz=record['complete_nnz'],dense_map_entries_initialized=0,
                   maximum_intermediate_coefficient_bits=record['maximum_intermediate_coefficient_bits'],
                   all_original_component_minors_independently_checked=all('independent_original_minor_mod_prime' in r for r in record['components']),
                   receipt_sha256=hashlib.sha256((args.output/(name+'.json')).read_bytes()).hexdigest())
        save();print(json.dumps(run),flush=True)
    assert pins=={name:hashlib.sha256((HERE/name).read_bytes()).hexdigest() for name in pins}
    result.update(passed=True,complete_native_maps=5)
    save()

if __name__=='__main__':main()
