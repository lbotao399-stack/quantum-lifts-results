#!/usr/bin/env python3
"""One complete group/charge/output interface for the registered native panel."""
import argparse
import hashlib
import json
from pathlib import Path
import os
import resource
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent


def solve(group,charges,requested_output,workdir,*,mode='optimized',workers=1):
    """Construct from definitions. Unsupported native charges fail explicitly."""
    tasks=json.loads((HERE/'TASKS.json').read_text())['tasks']
    match=[t for t in tasks if (t['group'],t['charges'],t['requested_output'])==(group,charges,requested_output)]
    if len(match)!=1:raise ValueError('Unsupported complete charge/output tuple; see TASKS.json. No reduced surrogate is substituted.')
    work=Path(workdir).resolve();work.mkdir(parents=True,exist_ok=True)
    assert not any(work.iterdir()),'The complete solver requires an empty work directory.'
    if workers<1 or workers>4:raise ValueError('Use one through four workers.')
    start=time.monotonic_ns();own_cpu=time.process_time_ns()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    if group=='Sp3':
        command=[sys.executable,'-B',str(HERE/'sp3.py'),'--rank','3','--weight',
                 *map(str,charges['dotted']+charges['theta']),'--length',str(charges['length']),
                 '--output',requested_output,'--mode',mode,'--workdir',str(work/'native')]
    elif group=='SU3':
        command=[sys.executable,'-B',str(HERE/'su3.py'),'--mode',mode,'--workdir',str(work/'native')]
    else:
        from public_inputs import prepare
        definitions=work/'definitions';source_manifest=prepare(definitions)
        (work/'source-inputs.json').write_text(json.dumps(source_manifest,indent=2)+'\n')
        command=[sys.executable,'-B',str(HERE/'so11.py'),'--sources',
                 str(definitions/'algorithms/dual_singlets_20261118'),'--work',str(work/'native'),
                 '--mode',mode,'--workers',str(workers)]
    with (work/'native.log').open('w') as log:
        completed=subprocess.run(command,env=env,stdout=log,stderr=subprocess.STDOUT)
    children=resource.getrusage(resource.RUSAGE_CHILDREN)
    result=dict(task=match[0]['id'],group=group,charges=charges,requested_output=requested_output,
                mode=mode,workers=workers,passed=completed.returncode==0,exit_code=completed.returncode,
                wall_ns=time.monotonic_ns()-start,parent_cpu_ns=time.process_time_ns()-own_cpu,
                completed_process_tree_child_cpu_seconds=children.ru_utime+children.ru_stime,
                command=command,registration_commit='56ea74f238757e8cd3126c2ea1393026aebd4ec1',
                task_specific_answers_supplied=False,
                input_manifest_sha256=hashlib.sha256((HERE/'TASKS.json').read_bytes()).hexdigest())
    (work/'RUN.json').write_text(json.dumps(result,indent=2)+'\n')
    if completed.returncode:raise RuntimeError(f'Native solver failed; see {work}/native.log')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--group',required=True)
    parser.add_argument('--charges',required=True,help='Complete native charge object as JSON.')
    parser.add_argument('--output',required=True)
    parser.add_argument('--workdir',type=Path,required=True)
    parser.add_argument('--mode',choices=('optimized','baseline','baseline-reduced'),default='optimized')
    parser.add_argument('--workers',type=int,default=1)
    args=parser.parse_args()
    print(json.dumps(solve(args.group,json.loads(args.charges),args.output,args.workdir,mode=args.mode,workers=args.workers)),flush=True)
