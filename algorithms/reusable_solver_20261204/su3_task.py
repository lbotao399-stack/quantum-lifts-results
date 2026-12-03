"""Complete SU3 panel construction, including freshly generated proper factors."""
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time
import urllib.request

HERE=Path(__file__).resolve().parent
NATIVE=HERE.parent/'su3_generator_20261124'


def run(work, sources=None):
    work=Path(work).resolve()
    work.mkdir(parents=True,exist_ok=True)
    assert not any(work.iterdir()),'A new construction requires an empty work directory.'
    start=time.monotonic();stages=[]
    sources=Path(sources).resolve() if sources else work/'sources'
    input_manifest=json.loads((HERE/'SU3_FACTOR_SOURCE_MANIFEST.json').read_text())
    for entry in input_manifest:
        path=sources/entry['path']
        if not path.exists():
            url='https://raw.githubusercontent.com/lbotao399-stack/quantum-lifts-results/'+entry['commit']+'/'+entry['path']
            data=urllib.request.urlopen(url,timeout=120).read()
            path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(data)
        assert hashlib.sha256(path.read_bytes()).hexdigest()==entry['sha256']
    def call(script,*arguments):
        script=Path(script)
        before=time.monotonic();label=f'{len(stages):02d}-{script.stem}'
        command=[sys.executable,'-u','-B',str(script),*map(str,arguments)]
        print(json.dumps({'stage_started':label}),flush=True)
        with (work/(label+'.log')).open('w') as log:
            subprocess.run(command,check=True,stdout=log,stderr=subprocess.STDOUT,
                           env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1'))
        stages.append(dict(script=str(script.relative_to(HERE.parent.parent)),
                           sha256=hashlib.sha256(script.read_bytes()).hexdigest(),
                           wall_seconds=time.monotonic()-before,log=label+'.log',exit_code=0))
        print(json.dumps({'stage_completed':label,'seconds':stages[-1]['wall_seconds']}),flush=True)

    call(HERE/'proper_factors.py','--sources',sources,'--work',work/'factors')
    call(HERE/'parity_channels.py',work/'factors')
    proper=work/'algorithms/su3_j30_classical_ranks/instanton_probe/outgoing_products.json'
    call(HERE/'proper_products.py','--output',proper)
    call(NATIVE/'characters.py')
    for length in (6,7,8):call(NATIVE/'prepare.py',length,'--output',work/f'stable{length}.pkl')
    for length in (6,7,8):call(NATIVE/'finite_frame.py',work/f'stable{length}.pkl',work/f'frame{length}')
    for length in (6,7):call(NATIVE/'maps.py',work,length)
    call(NATIVE/'products.py',proper,work/'products.pkl')
    call(NATIVE/'extract.py',work)
    call(NATIVE/'relation_test.py',work)
    call(NATIVE/'export.py',work,work/'certificate')
    call(NATIVE/'verify.py',work/'certificate','--skip-manifest','--rational-ranks','--receipt',work/'exact_verification.json')
    call(NATIVE/'independent_verify.py',work/'certificate','--receipt',work/'independent_verification.json')
    factor_receipt=json.loads((work/'factors/proper-factor-receipt.json').read_text())
    products=json.loads(proper.read_text())
    result=dict(passed=True,group='SU3',requested_output='primitive_generator',
                complete_native_charges=dict(theta=[3,0,0],dotted=[4,4],dotted_spin=0,charge_conjugation=-1,lengths=[6,7,8]),
                supplied_state=False,supplied_kernel=False,supplied_rank=False,supplied_dual=False,
                answer_artifacts_read=False,proper_factors_fresh=factor_receipt,
                proper_product_representatives_fresh=products['proper_product_dimension'],
                summary=json.loads((work/'certificate/summary.json').read_text()),
                exact_verification=json.loads((work/'exact_verification.json').read_text()),
                independent_verification=json.loads((work/'independent_verification.json').read_text()),
                source_inputs=input_manifest,stages=stages,wall_seconds=time.monotonic()-start,
                child_user_seconds=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime,
                child_system_seconds=resource.getrusage(resource.RUSAGE_CHILDREN).ru_stime,
                comparison_scope='Complete native charge block, all proper-factor channels, all finite-colour relations, primitive representative and full exact dual. Original result numbers in source assertions are post-computation controls, not rank or vector inputs.')
    (work/'task-receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    return result
