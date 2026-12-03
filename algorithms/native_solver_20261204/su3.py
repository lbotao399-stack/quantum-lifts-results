#!/usr/bin/env python3
"""Full fresh SU(3) task, including proper factors and independent checks."""
from pathlib import Path
import argparse
import hashlib
import json
import os
import pickle
import resource
import subprocess
import sys
import time
import traceback

HERE=Path(__file__).resolve().parent
ORIGINAL=HERE.parent/'su3_generator_20261124'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def stage(work,name,mode,length):
    import su3_optimized as optimized
    import su3_solve as complete
    if name=='prepare':
        assert mode=='optimized'
        optimized.prepare(length,work/f'stable{length}.pkl')
    elif name=='frames':
        assert mode=='optimized'
        optimized.finite_frames(pickle.loads((work/f'stable{length}.pkl').read_bytes()),work/f'frame{length}')
    elif name=='maps':
        assert mode=='optimized'
        optimized.build_maps(work,length)
    elif name=='products':complete.generate_products(work)
    elif name=='solve':complete.solve(work,mode)
    elif name=='export':complete.export(work,work/'certificate')
    else:raise ValueError(name)


def run_complete(group,charges,requested_output,workdir,mode='optimized',definitions=None):
    if group!='SU3' or charges!={'theta':[3,0,0],'dotted':[4,4],'length':7,
        'colour_conjugation':-1,'dotted_spin':0,'flavour_highest_weight':[3,0]}:
        raise ValueError('This registered complete SU3 task requires every exact native charge in TASKS.json.')
    if requested_output!='complete-primitive-generator' or mode not in ('optimized','baseline'):
        raise ValueError('Unsupported requested output or implementation.')
    work=Path(workdir).resolve();work.mkdir(parents=True,exist_ok=True)
    assert not any(work.iterdir()),'Use a fresh empty work directory.'
    wall=time.monotonic_ns();cpu=time.process_time_ns();stages=[]
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    def call(name,script,*arguments):
        started=time.monotonic_ns()
        command=[sys.executable,'-B',str(script),*map(str,arguments)]
        with (work/f'{len(stages):02d}-{name}.log').open('w') as log:
            subprocess.run(command,check=True,env=env,stdout=log,stderr=subprocess.STDOUT)
        stages.append(dict(name=name,command=command,wall_ns=time.monotonic_ns()-started,exit_code=0))
        print(json.dumps(stages[-1]),flush=True)
    try:
        if definitions is None:
            definitions=work/'definitions'
            call('public_code_inputs',HERE/'public_inputs.py',definitions,'--manifest',work/'source-inputs.json')
        else:
            definitions=Path(definitions).resolve()
            assert all(p.suffix in ('.py','.cpp','.hpp','.h') for p in definitions.rglob('*') if p.is_file())
            (work/'source-inputs.json').write_text(json.dumps(dict(public_code_only=True,
                files=[dict(path=str(p.relative_to(definitions)),sha256=sha(p))
                       for p in sorted(definitions.rglob('*')) if p.is_file()]),indent=2)+'\n')
        call('native_characters',ORIGINAL/'characters.py')
        for length in (6,7,8):
            if mode=='baseline':call(f'prepare{length}',ORIGINAL/'prepare.py',length,'--output',work/f'stable{length}.pkl')
            else:call(f'prepare{length}',__file__,'--stage','prepare','--workdir',work,'--length',length)
        for length in (6,7,8):
            if mode=='baseline':call(f'frames{length}',ORIGINAL/'finite_frame.py',work/f'stable{length}.pkl',work/f'frame{length}')
            else:call(f'frames{length}',__file__,'--stage','frames','--workdir',work,'--length',length)
        for length in (6,7):
            if mode=='baseline':call(f'maps{length}',ORIGINAL/'maps.py',work,length)
            else:call(f'maps{length}',__file__,'--stage','maps','--workdir',work,'--length',length)
        call('proper_factor_native_matrices',HERE/'su3_factors.py',definitions,work/'factors.json.gz')
        for name in ('products','solve','export'):
            call(name,__file__,'--stage',name,'--workdir',work,'--mode',mode)
        call('complete_Cartan_injectivity',HERE/'su3_cartan.py',work/'certificate')
        call('independent_complete_Cartan_minor',HERE/'su3_cartan_verify.py',work/'certificate')
        call('complete_exact_verification',HERE/'su3_verify.py',work/'certificate','--receipt',work/'verification.json')
        call('independent_complete_polynomial',ORIGINAL/'independent_verify.py',work/'certificate',
             '--receipt',work/'independent-polynomial.json')
        call('independent_all_frame_minors',HERE.parent/'common_native_engine_20261204/independent_su3_frames.py',
             '--certificate',work/'certificate','--output',work/'independent-frames.json')
        usage=resource.getrusage(resource.RUSAGE_CHILDREN)
        result=dict(passed=True,group=group,charges=charges,requested_output=requested_output,mode=mode,
                    summary=json.loads((work/'summary.json').read_text()),
                    wall_ns=time.monotonic_ns()-wall,parent_cpu_ns=time.process_time_ns()-cpu,
                    child_cpu_seconds=usage.ru_utime+usage.ru_stime,stages=stages,
                    native_reconstruction_included=True,all_114_factors_generated=True,
                    archived_task_answer_inputs=False,all_decisive_verification_included=True,
                    certificate_sha256={p.name:sha(p) for p in sorted((work/'certificate').iterdir()) if p.is_file()},
                    verification_sha256={name:sha(work/name) for name in ('verification.json','independent-polynomial.json','independent-frames.json')})
        (work/'complete_run.json').write_text(json.dumps(result,indent=2)+'\n')
        return result
    except Exception as error:
        (work/'failure.json').write_text(json.dumps(dict(passed=False,error=repr(error),traceback=traceback.format_exc(),
            completed_stages=stages,wall_ns=time.monotonic_ns()-wall),indent=2)+'\n')
        raise


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workdir',type=Path,required=True)
    parser.add_argument('--definitions',type=Path)
    parser.add_argument('--mode',choices=('optimized','baseline'),default='optimized')
    parser.add_argument('--stage',choices=('prepare','frames','maps','products','solve','export'))
    parser.add_argument('--length',type=int)
    args=parser.parse_args()
    if args.stage:stage(args.workdir,args.stage,args.mode,args.length)
    else:
        result=run_complete('SU3',{'theta':[3,0,0],'dotted':[4,4],'length':7,'colour_conjugation':-1,
            'dotted_spin':0,'flavour_highest_weight':[3,0]},'complete-primitive-generator',args.workdir,args.mode,args.definitions)
        print(json.dumps({k:v for k,v in result.items() if k not in ('stages','certificate_sha256')}),flush=True)
