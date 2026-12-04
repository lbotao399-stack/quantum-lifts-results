"""Fresh exact replay of the -112 relative class identity in all 2,689 finite-colour coordinates."""
from replay_formal import HERE, REPO
import json
import pickle
import time

import omega_return as o
from trace_descent import settings

def main():
    settings()
    before=time.monotonic()
    root=REPO/'algorithms/dual_singlets_20261118/taylor_hooks/bmn_633'
    with (HERE/'formal_rows.pkl').open('rb') as src:
        rows=pickle.load(src)
    # Reuse only rows freshly rebuilt in this audit; every action, substitution,
    # projection, frame, and rational zero below is computed again natively.
    o.load_primitive=lambda path:(rows['primitive'],rows['polynomial'])
    o.correction_from_archive=lambda path:rows['correction']
    print('Computing Q1 K and the four lowering/raising substitutions',flush=True)
    returned,reference=o.returned_rows(root/'primitive.json.gz',HERE/'formal_fresh.json.gz')
    print('Returned rows',len(returned),len(reference),flush=True)
    with (HERE/'returned_rows.pkl').open('wb') as out:
        pickle.dump({'returned':returned,'reference':reference},out)
    record=o.replay_boundary(returned,reference,root/'relative.json.gz',2719409)
    record.update(
        scope='Fresh exact replay of the archived rational boundary coefficients on a newly generated character-dimension-saturated integer frame. The scalar -112 is verified, not inferred from one modular residue. Other rank claims are certified by companion replays rather than by this identity alone.',
        source_commit='9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9',
        elapsed_seconds=time.monotonic()-before,
    )
    (HERE/'relative_fresh_receipt.json').write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record,indent=2),flush=True)

if __name__=='__main__':
    main()
