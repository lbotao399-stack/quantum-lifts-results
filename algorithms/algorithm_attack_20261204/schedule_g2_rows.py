#!/usr/bin/env python3
"""Schedule explicit G2 row intervals from immutable reconstruction prefixes."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys
import time

from rebuild_g2_source_minors_derived import atomic_json, sha


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs',type=Path,required=True)
    parser.add_argument('--prefixes',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--library',type=Path,required=True)
    parser.add_argument('--controls',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--rows',type=int,default=40)
    parser.add_argument('--cache-mib',type=int,default=64)
    args=parser.parse_args()
    assert 1<=args.workers<=6 and args.rows>=1
    output=args.output.resolve();output.mkdir(parents=True,exist_ok=True)
    manifest=json.loads((args.prefixes/'PREFIX_MANIFEST.json').read_text())
    queues={}
    for spin in range(1,10):
        path=args.prefixes/('s%d-progress.json'%spin)
        assert sha(path)==manifest['spins'][str(spin)]['receipt_sha256']
        row=json.loads(path.read_text())
        start,stop=row['completed_rows'],row['rank']
        step=min(args.rows,8) if spin==1 else args.rows
        queues[spin]=[dict(spin=spin,first_row=i,stop_row=min(i+step,stop))
                      for i in range(start,stop,step)]
    tasks=[]
    while any(queues.values()):
        for spin in (3,4,2,5,1,6,7,8,9):
            if queues[spin]:tasks.append(queues[spin].pop(0))
    driver=Path(__file__).resolve().with_name('rebuild_g2_source_rows.py')
    plan=dict(prefix_manifest_sha256=sha(args.prefixes/'PREFIX_MANIFEST.json'),
              scheduler_sha256=sha(__file__),range_driver_sha256=sha(driver),
              library_sha256=sha(args.library),controls_sha256=sha(args.controls),
              maximum_workers=args.workers,tasks=tasks,
              scope='Scheduling only. Every row is constructed and checked in the independent range driver; exact full coverage is enforced again by the separate assembler.')
    assert not (output/'INTERVAL_PLAN.json').exists(),'Use a fresh range output directory.'
    atomic_json(output/'INTERVAL_PLAN.json',plan)
    started=time.monotonic()

    def run(task):
        prefix='s%d-rows-%d-%d'%(task['spin'],task['first_row'],task['stop_row'])
        command=[sys.executable,str(driver),'--inputs',str(args.inputs.resolve()),
                 '--output',str(output),'--spin',str(task['spin']),
                 '--start',str(task['first_row']),'--stop',str(task['stop_row']),
                 '--library',str(args.library.resolve()),'--controls',str(args.controls.resolve()),
                 '--cache-mib',str(args.cache_mib)]
        with (output/(prefix+'.log')).open('wb') as handle:
            result=subprocess.run(command,stdout=handle,stderr=subprocess.STDOUT,check=False)
        receipt=output/(prefix+'.json')
        record=dict(**task,exit_code=result.returncode,
                    receipt_sha256=sha(receipt) if receipt.exists() else None)
        assert result.returncode==0,(prefix,result.returncode)
        assert json.loads(receipt.read_text())['status']=='complete_range',prefix
        print(json.dumps(record),flush=True)
        return record

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures=[pool.submit(run,task) for task in tasks]
        completed=[future.result() for future in as_completed(futures)]
    result=dict(status='all_scheduled_intervals_complete',intervals=len(completed),
                records=sorted(completed,key=lambda x:(x['spin'],x['first_row'])),
                plan_sha256=sha(output/'INTERVAL_PLAN.json'),
                wall_seconds=time.monotonic()-started,scheduler_sha256=sha(__file__))
    atomic_json(output/'SCHEDULE_RECEIPT.json',result)
    print(json.dumps({key:value for key,value in result.items() if key!='records'}),flush=True)


if __name__=='__main__':
    main()
