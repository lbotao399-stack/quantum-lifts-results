"""Preserve a complete F4 native trace-bank attempt with exact stage ranks."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import time
import numpy as np

from bank import recipes
from native_batch import NativeBatch
from incremental_rank import IncrementalRank

HERE=Path(__file__).resolve().parent
CHUNK=64


def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path,value):
    temp=path.with_suffix('.writing.json')
    temp.write_text(json.dumps(value,sort_keys=True,indent=2)+'\n');temp.replace(path)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--library',type=Path,required=True)
    parser.add_argument('--build-receipt',type=Path,required=True)
    parser.add_argument('--max-blocks',type=int)
    args=parser.parse_args()
    plan=json.loads((HERE/'plan.json').read_text());out=args.output;out.mkdir(parents=True,exist_ok=True)
    # process_time starts at interpreter creation, so a zero origin includes
    # imports and argument parsing in every resumed process's CPU charge.
    cpu_start=0.0;wall_start=time.monotonic()
    files=['plan.json','bank.py','batched_trace.py','native_batch.py','native_words.cpp',
           'incremental_rank.py','run.py','build.py']
    source_hashes={name:digest(HERE/name) for name in files}
    for name in ['f4_resume_20261204/opened_gradient.py',
                 'f4_complete_action_20261204/literal_trace.py',
                 'f4_complete_action_20261204/native_jets.py',
                 'f4_action_completion_20261204/trace-partition-bounds.json']:
        source_hashes['../'+name]=digest(HERE.parent/name)
    native_path=HERE.parent/'f4_resume_20261204/native26.json.gz'
    source_hashes['native26.json.gz']=digest(native_path)
    build=json.loads(args.build_receipt.read_text())
    if build['source_sha256']!=source_hashes['native_words.cpp'] or build['binary_sha256']!=digest(args.library):
        raise ValueError('compiler receipt does not authenticate this backend')
    if build['exit_status']!=0:raise ValueError('compiler did not exit successfully')
    state_path=out/'state.json'
    if state_path.exists():
        state=json.loads(state_path.read_text())
        if state['source_hashes']!=source_hashes:raise ValueError('resumed scientific code/input changed')
        if state['library_sha256']!=digest(args.library):raise ValueError('resumed library changed')
        if state['build_receipt_sha256']!=digest(args.build_receipt):raise ValueError('resumed compiler receipt changed')
        if state['status'] in ('complete_basis','complete_bank','budget_exhausted'):
            raise ValueError('completed attempts are immutable')
        if digest(out/'recipes.json')!=state['recipe_sha256']:raise ValueError('recipe bank changed')
        bank=json.loads((out/'recipes.json').read_text())
    else:
        bank=recipes(plan['recipe_count'],plan['recipe_seed'])
        write_json(out/'recipes.json',bank)
        (out/'build-receipt.json').write_bytes(args.build_receipt.read_bytes())
        state={'schema':'f4-native-middle-attempt-v1','source_hashes':source_hashes,
               'library_sha256':digest(args.library),'recipe_sha256':digest(out/'recipes.json'),
               'build_receipt_sha256':digest(args.build_receipt),
               'started_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),
               'status':'running','completed_recipes':0,'ranked_recipes':0,'rank':0,
               'cpu_seconds':build['cpu_seconds'],'wall_seconds':build['wall_seconds'],
               'peak_rss_bytes':build['peak_rss_bytes'],'stages':[],'runs':[],
               'complete_native_dimension':3720,'points_claimed':0}
        write_json(state_path,state)
    already_cpu=state['cpu_seconds'];already_wall=state['wall_seconds']
    remaining=plan['resource_limits']['process_cpu_seconds']-already_cpu
    if remaining<30:raise ValueError('insufficient remaining registered CPU budget')
    resource.setrlimit(resource.RLIMIT_CPU,(int(remaining),int(remaining)+5))
    cap=plan['resource_limits']['address_space_bytes'];resource.setrlimit(resource.RLIMIT_AS,(cap,cap))
    columns=len(plan['point_seeds'])*312
    ranker=IncrementalRank(columns,args.library)
    if state['ranked_recipes']:
        if digest(out/'rank-state.npz')!=state['rank_state_sha256']:raise ValueError('rank checkpoint changed')
        ranker.load(out/'rank-state.npz')
    engine=NativeBatch(plan['point_seeds'],1009,args.library,
                       cache_size=plan['resource_limits']['maximum_cache_entries'])
    processed=0
    def checkpoint(status='running'):
        state['cpu_seconds']=already_cpu+time.process_time()-cpu_start
        state['wall_seconds']=already_wall+time.monotonic()-wall_start
        state['peak_rss_bytes']=max(state.get('peak_rss_bytes',0),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024)
        state['status']=status;state['cache']=engine.stats()
        write_json(state_path,state)
    try:
        for start in range(state['ranked_recipes'],len(bank),CHUNK):
            stop=min(start+CHUNK,len(bank))
            frame_path=out/f'frame-{start:05d}.npy';action_path=out/f'action-{start:05d}.npy'
            mode='r+' if frame_path.exists() else 'w+'
            frame=np.lib.format.open_memmap(frame_path,mode=mode,dtype='<u2',shape=(stop-start,len(plan['point_seeds']),312))
            action=np.lib.format.open_memmap(action_path,mode=mode,dtype='<u2',shape=(stop-start,len(plan['point_seeds'])))
            for index in range(max(start,state['completed_recipes']),stop):
                if already_cpu+time.process_time()-cpu_start > plan['resource_limits']['process_cpu_seconds']-90:
                    checkpoint('budget_exhausted');return
                coordinates,values=engine.evaluate(bank[index]['traces'])
                frame[index-start]=coordinates.reshape(len(plan['point_seeds']),312)
                action[index-start]=values
                frame.flush();action.flush()
                state['completed_recipes']=index+1
                checkpoint()
            increment=ranker.add(np.asarray(frame).reshape(stop-start,columns),range(start,stop))
            ranker.save(out/'rank-state.npz')
            state['rank_state_sha256']=digest(out/'rank-state.npz')
            state['ranked_recipes']=stop;state['rank']=len(ranker.pivots)
            state['stages'].append({'recipes':stop,'rank':state['rank'],'increment':increment,
                                    'frame_sha256':digest(frame_path),'action_sha256':digest(action_path),
                                    'cpu_seconds':already_cpu+time.process_time()-cpu_start})
            checkpoint()
            print(json.dumps({'recipes':stop,'rank':state['rank'],'cpu_seconds':state['cpu_seconds'],
                              'peak_rss_bytes':state['peak_rss_bytes']}),flush=True)
            processed+=1
            if state['rank']==3720:
                checkpoint('complete_basis');return
            if args.max_blocks and processed>=args.max_blocks:
                checkpoint('paused');return
        checkpoint('complete_bank')
    except BaseException as error:
        state['error']={'type':type(error).__name__,'message':str(error)}
        checkpoint('interrupted');raise
    finally:
        state['runs'].append({'cpu_seconds':time.process_time()-cpu_start,
                              'wall_seconds':time.monotonic()-wall_start,'ending_status':state['status']})
        checkpoint(state['status']);engine.close()


if __name__=='__main__':main()
