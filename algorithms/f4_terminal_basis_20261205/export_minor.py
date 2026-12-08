"""Export an exact minor of original terminal recipes, never reduced rows."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import resource
import time
import numpy as np
from flint import nmod_mat


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--attempt',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    start=time.process_time()
    if args.output.exists():
        raise ValueError('minor packets are immutable; use a fresh directory')
    state=json.loads((args.attempt/'state.json').read_text())
    rank_path=args.attempt/state['rank_state_file']
    if sha(rank_path)!=state['rank_state_sha256']:
        raise ValueError('rank checkpoint changed during export')
    saved=np.load(rank_path,allow_pickle=False)
    selected=list(map(int,saved['selected']))
    columns=list(map(int,saved['pivots']))
    rank=len(selected)
    if rank!=state['rank'] or len(columns)!=rank or len(set(selected))!=rank or len(set(columns))!=rank:
        raise ValueError('rank checkpoint is malformed')
    minor=np.zeros((rank,rank),dtype='<u2')
    blocks={}
    for i,origin in enumerate(selected):
        first=origin//32*32
        if first not in blocks:
            path=args.attempt/f'frame-{first:05d}.npy'
            expected=next(x['frame_sha256'] for x in state['stages'] if x['recipes']==first+32)
            if sha(path)!=expected:
                raise ValueError('completed native frame changed')
            blocks[first]=np.load(path,allow_pickle=False).reshape(32,-1)
        minor[i]=blocks[first][origin-first,columns]
    flat=memoryview(np.ascontiguousarray(minor)).cast('B').cast('H')
    determinant=int(nmod_mat(rank,rank,flat,1009).det())
    if not determinant:
        raise ArithmeticError('original-recipe minor is singular')
    args.output.mkdir(parents=True)
    raw=minor.astype('<u2').tobytes()
    packed=gzip.compress(raw,mtime=0)
    (args.output/'minor.u16.gz').write_bytes(packed)
    bank=json.loads((args.attempt/'recipes.json').read_text())
    chosen=[bank[i] for i in selected]
    (args.output/'recipes.json').write_text(json.dumps(chosen,separators=(',',':'))+'\n')
    here=Path(__file__).resolve().parent
    plan=json.loads((here/'plan.json').read_text())
    certificate={'schema':'f4-native-terminal-minor-v1','prime':1009,'rank_lower_bound':rank,
                 'complete_native_dimension':704,'native_basis_complete':rank==704,
                 'prefix_recipes':state['ranked_recipes'],'row_recipe_indices':selected,
                 'column_point_coordinate_indices':columns,'shape':[rank,rank],
                 'minor_determinant':determinant,'point_seeds':plan['point_seeds'],
                 'minor_uncompressed_sha256':hashlib.sha256(raw).hexdigest(),
                 'minor_compressed_sha256':hashlib.sha256(packed).hexdigest(),
                 'recipe_sha256':sha(args.output/'recipes.json'),
                 'source_hashes':state['source_hashes'],'rank_state_sha256':state['rank_state_sha256'],
                 'classical_action':'Exactly zero on every first-jet recipe by the native derivation rule.',
                 'scope':'Independence minor only; no sampled relation or rational dual inferred.',
                 'score_points':0,'cpu_seconds':time.process_time()-start,
                 'peak_rss_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024}
    (args.output/'certificate.json').write_text(json.dumps(certificate,indent=2)+'\n')
    print(json.dumps({'rank':rank,'determinant':determinant,'original_recipe_rows':len(chosen)}))


if __name__=='__main__':
    main()
