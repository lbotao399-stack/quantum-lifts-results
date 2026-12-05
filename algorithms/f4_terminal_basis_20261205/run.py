"""Bounded complete terminal-bank reconstruction with authenticated restart."""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import time
import numpy as np
from bank import recipes
from batched_terminal import BatchedTerminal, HERE
from incremental_rank import IncrementalRank

CHUNK = 32


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, value):
    temporary = path.with_name(path.name+'.tmp')
    temporary.write_text(json.dumps(value, sort_keys=True, indent=2)+'\n')
    temporary.replace(path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--library', type=Path, required=True)
    parser.add_argument('--build-receipt', type=Path, required=True)
    parser.add_argument('--max-blocks', type=int)
    args = parser.parse_args()
    wall_start = time.monotonic()
    registration = json.loads((HERE/'registration.json').read_text())
    root = HERE.parents[1]
    for name, expected in registration['source_sha256'].items():
        if digest(root/name) != expected:
            raise ValueError('registered source changed: '+name)
    plan = json.loads((HERE/'plan.json').read_text())
    controls = json.loads((HERE/'arithmetic-controls.json').read_text())
    if not controls['passed'] or controls['complete_coordinate_comparisons'] != 1664:
        raise ValueError('complete arithmetic controls required')
    build = json.loads(args.build_receipt.read_text())
    cpp = HERE.parent/'f4_complete_source_20261205/native_words.cpp'
    if build['source_sha256'] != digest(cpp) or build['binary_sha256'] != digest(args.library) or build['exit_status'] != 0:
        raise ValueError('native binary is not authenticated by its build receipt')
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    state_path = out/'state.json'
    source_hashes = registration['source_sha256']
    if state_path.exists():
        state = json.loads(state_path.read_text())
        if state['source_hashes'] != source_hashes or state['registration_sha256'] != digest(HERE/'registration.json'):
            raise ValueError('resumed code, plan or input changed')
        if state['library_sha256'] != digest(args.library) or state['build_receipt_sha256'] != digest(args.build_receipt):
            raise ValueError('resumed binary or toolchain receipt changed')
        if state['status'] in ('complete_basis','complete_bank','budget_exhausted'):
            raise ValueError('completed attempts are immutable')
        if digest(out/'recipes.json') != state['recipe_sha256']:
            raise ValueError('recipe bank changed')
        bank = json.loads((out/'recipes.json').read_text())
        for block in state['stages']:
            start = block['recipes']-CHUNK
            if digest(out/f'frame-{start:05d}.npy') != block['frame_sha256'] or digest(out/f'scalar-{start:05d}.npy') != block['scalar_sha256']:
                raise ValueError('completed block changed')
        if 'partial_block' in state:
            partial = state['partial_block']
            if partial['completed_recipes'] != state['completed_recipes']:
                raise ValueError('partial block prefix disagrees with checkpoint')
            start = partial['start']
            if len(partial['rows']) != state['completed_recipes']-start:
                raise ValueError('partial block row count changed')
            frame = np.load(out/f'frame-{start:05d}.npy',allow_pickle=False)
            scalar = np.load(out/f'scalar-{start:05d}.npy',allow_pickle=False)
            for offset, row in enumerate(partial['rows']):
                if row['index'] != start+offset or hashlib.sha256(frame[offset].tobytes()).hexdigest() != row['frame_sha256'] or hashlib.sha256(scalar[offset].tobytes()).hexdigest() != row['scalar_sha256']:
                    raise ValueError('completed partial-block vectors changed')
    else:
        bank = recipes(plan['recipe_count'], plan['recipe_seed'])
        write(out/'recipes.json', bank)
        (out/'build-receipt.json').write_bytes(args.build_receipt.read_bytes())
        state = {'schema':'f4-native-terminal-attempt-v1','source_hashes':source_hashes,
                 'registration_sha256':digest(HERE/'registration.json'),
                 'library_sha256':digest(args.library),'build_receipt_sha256':digest(args.build_receipt),
                 'recipe_sha256':digest(out/'recipes.json'),'status':'running',
                 'completed_recipes':0,'ranked_recipes':0,'rank':0,'stages':[],'runs':[],
                 'cpu_seconds':build['cpu_seconds'],'wall_seconds':build['wall_seconds'],
                 'peak_rss_bytes':build['peak_rss_bytes'],'complete_native_dimension':704,
                 'points_claimed':0}
        write(state_path, state)
    already_cpu = state['cpu_seconds']
    already_wall = state['wall_seconds']
    remaining = plan['resource_limits']['process_cpu_seconds']-already_cpu
    if remaining < 60:
        raise ValueError('registered CPU budget insufficient for restart')
    resource.setrlimit(resource.RLIMIT_CPU,(int(remaining),int(remaining)+5))
    cap = plan['resource_limits']['address_space_bytes']
    resource.setrlimit(resource.RLIMIT_AS,(cap,cap))
    columns = len(plan['point_seeds'])*208
    ranker = IncrementalRank(columns, args.library)
    if state['ranked_recipes']:
        if digest(out/state['rank_state_file']) != state['rank_state_sha256']:
            raise ValueError('rank checkpoint changed')
        ranker.load(out/state['rank_state_file'])
    engine = BatchedTerminal(plan['point_seeds'], plan['prime'], args.library,
                             cache_size=plan['resource_limits']['maximum_cache_entries'])

    def checkpoint(status='running'):
        # process_time includes imports and every resumed interpreter's work.
        state.update(cpu_seconds=already_cpu+time.process_time(),
                     wall_seconds=already_wall+time.monotonic()-wall_start,
                     peak_rss_bytes=max(state['peak_rss_bytes'],resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024),
                     status=status,cache=engine.stats())
        write(state_path,state)

    processed = 0
    try:
        for start in range(state['ranked_recipes'], len(bank), CHUNK):
            stop = min(start+CHUNK,len(bank))
            frame_path = out/f'frame-{start:05d}.npy'
            scalar_path = out/f'scalar-{start:05d}.npy'
            mode = 'r+' if frame_path.exists() else 'w+'
            frame = np.lib.format.open_memmap(frame_path,mode=mode,dtype='<u2',shape=(stop-start,len(plan['point_seeds']),208))
            scalar = np.lib.format.open_memmap(scalar_path,mode=mode,dtype='<u2',shape=(stop-start,len(plan['point_seeds'])))
            if state['completed_recipes'] == start:
                state['partial_block'] = {'start':start,'completed_recipes':start,'rows':[]}
            for index in range(max(start,state['completed_recipes']),stop):
                if already_cpu+time.process_time() > plan['resource_limits']['process_cpu_seconds']-90:
                    checkpoint('budget_exhausted')
                    return
                coordinates, values = engine.evaluate(bank[index]['traces'])
                frame[index-start] = coordinates.reshape(len(plan['point_seeds']),208)
                scalar[index-start] = values
                frame.flush()
                scalar.flush()
                state['completed_recipes'] = index+1
                state['partial_block']['completed_recipes'] = index+1
                state['partial_block']['rows'].append({'index':index,
                    'frame_sha256':hashlib.sha256(frame[index-start].tobytes()).hexdigest(),
                    'scalar_sha256':hashlib.sha256(scalar[index-start].tobytes()).hexdigest()})
                checkpoint()
            increment = ranker.add(np.asarray(frame).reshape(stop-start,columns),range(start,stop))
            if len(ranker.pivots)>704:
                raise ArithmeticError('terminal character upper bound exceeded')
            rank_path = out/f'rank-state-{stop:05d}.npz'
            ranker.save(rank_path)
            state.update(ranked_recipes=stop,rank=len(ranker.pivots),rank_state_sha256=digest(rank_path),rank_state_file=rank_path.name)
            state.pop('partial_block',None)
            state['stages'].append({'recipes':stop,'rank':state['rank'],'increment':increment,
                                    'frame_sha256':digest(frame_path),'scalar_sha256':digest(scalar_path),
                                    'cpu_seconds':already_cpu+time.process_time()})
            checkpoint()
            print(json.dumps({k:state[k] for k in ('ranked_recipes','rank','cpu_seconds','peak_rss_bytes')}),flush=True)
            processed += 1
            if state['rank']==704:
                checkpoint('complete_basis')
                return
            if args.max_blocks and processed>=args.max_blocks:
                checkpoint('paused')
                return
        checkpoint('complete_bank')
    except BaseException as error:
        state['error']={'type':type(error).__name__,'message':str(error)}
        checkpoint('interrupted')
        raise
    finally:
        state['runs'].append({'cpu_seconds':time.process_time(),
                              'wall_seconds':time.monotonic()-wall_start,'ending_status':state['status']})
        checkpoint(state['status'])
        engine.close()


if __name__=='__main__':
    main()
