#!/usr/bin/env python3
"""Fresh two-worker complete classical Sp4 quotient and independent replay.

All task-dependent mathematical artifacts are regenerated.  The pipeline
retains every formal derivative sector, finite identity and incoming image.
Its output makes no primitive-family, higher-differential or budget claim.
"""
import argparse
import json
import os
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE))
from construct_omega import load,output,native,WEIGHT,LENGTH,RANK


def finalize(formal,frames):
    formal=Path(formal);frames=Path(frames)
    result=load(formal/'quotient_stage_complete.json');assert result['passed']
    fullframes=load(frames/'native_frames.json.gz');assert sorted(map(int,fullframes))==[10,11,12]
    shutil.copy2(frames/'native_frames.json.gz',formal/'native_frames.json.gz')
    names=['formal_complex.json.gz','native_frames.json.gz','quotient.json.gz','stable_certificate.json',
           'identity_proof.json','representative_proof.json','detector_proof.json','finite_certificate.json',
           'formal_outgoing_coordinates.json.gz','selected_outgoing.provenance.json',
           'identity_outgoing_coordinates.json.gz']
    hashes={name:native.sha256(formal/name) for name in names}
    pins={item['path']:item for item in load(formal/'source_pins.json')['pins']}
    for filename in ['construct_omega.py','integer_omega.py','integer_word_zero.py','integer_word_frame.cpp',
                     'finish_omega.py','outgoing_coordinates.py','quotient_stage.py','run_complete.py',
                     'coordinate_quotient.py','modular_outgoing.py','stream_packet.py']:
        path=HERE/filename;pins[str(path.relative_to(ROOT))]={'path':str(path.relative_to(ROOT)),'sha256':native.sha256(path),'bytes':path.stat().st_size}
    for source in load(formal/'quotient_stage_inputs.json')['source_pins']:
        assert source['sha256']==pins[source['path']]['sha256']
    finite=load(formal/'finite_certificate.json')
    record={'passed':True,'group':'Sp','rank':RANK,'weight':WEIGHT,'centre_length':LENGTH,
        'all_adjacent_lengths':[10,11,12],'level':32,'coefficient_field':'Q','mode':'complete_staged_native_construction',
        'requested_output':'complete-fortuity-quotient','native_evaluated_rank':RANK,
        'source_only_inputs':sorted(pins.values(),key=lambda x:x['path']),'output_sha256':hashes,
        'formal_generation':{str(i):load(formal/f'formal_length{i}.json.gz')['counts'] for i in [10,11,12]},
        'characters':{str(i):load(formal/f'formal_length{i}.json.gz')['characters'] for i in [10,11,12]},
        'finite_certificate':finite,'no_archived_target_inputs':True,
        'native_algebraic_scope':'Complete registered Taylor block, every derivative distribution, full formal predecessor map, all source finite identities, exact finite outgoing map and complete connecting-map duals.',
        'primitive_quotient_decided':False,'novelty_decided':False,'quantum_lift_or_physical_claim':False,
        'construction_resource_scope':'Read the complete staged process logs. No speedup or Pro-budget achievement is claimed.',
        'independent_verification_pending':True}
    output(formal/'receipt.json',record)
    return record


def available(path):
    if not path.exists():return False
    try:load(path);return True
    except (EOFError,ValueError,OSError):return False


def fresh(work,verify=True):
    work=Path(work).resolve();work.mkdir(parents=True,exist_ok=True)
    assert not any(work.iterdir()),'A fresh construction requires an empty workspace.'
    formal=work/'formal';frames=work/'frames';formal.mkdir();frames.mkdir()
    environment=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    cpus=sorted(os.sched_getaffinity(0));assert cpus
    start=time.monotonic_ns();cpu=time.process_time_ns();jobs={};streams=[]
    events=[]
    def launch(name,args,core):
        log=(work/(name+'.log')).open('w');streams.append(log)
        command=['taskset','-c',str(cpus[core%len(cpus)]),sys.executable,'-B',str(HERE/args[0]),*map(str,args[1:])]
        jobs[name]=subprocess.Popen(command,cwd=ROOT,env=environment,stdout=log,stderr=subprocess.STDOUT)
        events.append({'event':'start','name':name,'command':command,'wall_ns':time.monotonic_ns()-start})
        output(work/'pipeline_progress.json',{'events':events})
    def success(name):return name in jobs and jobs[name].poll()==0
    try:
        launch('formal',['construct_omega.py','--workdir',formal,'--through','formal'],0)
        while True:
            for name,job in jobs.items():
                code=job.poll()
                if code is not None and code!=0:raise RuntimeError((name,'failed',code))
            if 'frames' not in jobs and available(formal/'formal_length12.json.gz'):
                launch('frames',['integer_omega.py','--formal-workdir',formal,'--workdir',frames,'--frames-only'],1)
            if success('formal') and 'coordinates' not in jobs:
                launch('coordinates',['outgoing_coordinates.py','--formal-workdir',formal],0)
            if success('coordinates') and available(frames/'frame_length12.json.gz') and 'quotient' not in jobs:
                launch('quotient',['quotient_stage.py','--formal-workdir',formal,'--frame-workdir',frames],0)
            if success('quotient') and success('frames'):break
            time.sleep(1)
        finalize(formal,frames)
        if verify:
            launch('independent',['verify_complete.py','--workdir',formal],0)
            assert jobs['independent'].wait()==0,'Independent verifier failed.'
        for job in jobs.values():assert job.wait()==0
        child=resource.getrusage(resource.RUSAGE_CHILDREN)
        record={'passed':True,'wall_ns':time.monotonic_ns()-start,'parent_cpu_ns':time.process_time_ns()-cpu,
                'completed_process_tree_child_cpu_seconds':child.ru_utime+child.ru_stime,
                'largest_single_child_ru_maxrss_kib_not_aggregate':child.ru_maxrss,
                'native_construction_and_all_requested_verification_included':True,'independent_verification_requested':verify,
                'fixed_logical_cpus':cpus[:2],'native_worker_limit':min(len(cpus),2),'events':events,
                'receipt_sha256':native.sha256(formal/'receipt.json'),'code_sha256':native.sha256(Path(__file__)),
                'no_performance_or_Pro_budget_claim':True}
        output(work/'complete_run.json',record);print(json.dumps(record,sort_keys=True),flush=True)
    except BaseException:
        for job in jobs.values():
            if job.poll() is None:job.terminate()
        for job in jobs.values():job.wait()
        output(work/'pipeline_failure.json',{'passed':False,'events':events,'exit_codes':{n:j.returncode for n,j in jobs.items()},'wall_ns':time.monotonic_ns()-start})
        raise
    finally:
        for stream in streams:stream.close()


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--workdir',type=Path)
    p.add_argument('--finalize-formal-workdir',type=Path);p.add_argument('--frame-workdir',type=Path)
    p.add_argument('--skip-independent-verification',action='store_true');a=p.parse_args()
    if a.finalize_formal_workdir:
        assert a.frame_workdir;finalize(a.finalize_formal_workdir,a.frame_workdir)
    else:
        assert a.workdir;fresh(a.workdir,not a.skip_independent_verification)
