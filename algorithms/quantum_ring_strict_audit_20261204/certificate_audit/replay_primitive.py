"""Fresh exact finite-colour Q0 K=P0 replay on a newly generated faithful frame."""
from replay_formal import HERE, REPO
from collections import Counter
import json
import pickle
import time

import mixed_incoming as m
from dual633_pairing import integral
from sp3_omega_actions import signed_frame
from trace_descent import evaluate

def main():
    before=time.monotonic()
    with (HERE/'classical_rows.pkl').open('rb') as src:
        rows=pickle.load(src)
    residual=Counter(m.q(rows['primitive']))
    residual.subtract(rows['polynomial'])
    integer,denominator=integral({w:c for w,c in residual.items() if c})
    print('Formal residual terms',len(integer),'denominator',denominator,flush=True)
    frames=signed_frame((0,0,6,3,3),10,1738401)
    print('Fresh faithful integer frame dimensions', {d:x['dimension'] for d,x in frames.items()},flush=True)
    values=evaluate([integer],frames,6,'Sp')[0]
    assert len(values)==1832 and not any(values)
    out={
        'scope':'Fresh exact integer evaluations in a character-dimension-saturated frame; no modular-zero inference.',
        'source_commit':'9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9',
        'seed':1738401,
        'primitive_terms':len(rows['primitive']),
        'product_terms':len(rows['polynomial']),
        'formal_residual_terms':len(integer),
        'formal_residual_denominator':denominator,
        'full_frame':{d:{'dimension':x['dimension'],'minor_mod_1000003':x['determinant_mod_prime']} for d,x in frames.items()},
        'exact_zero_coordinates':len(values),
        'elapsed_seconds':time.monotonic()-before,
    }
    (HERE/'primitive_fresh_receipt.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2),flush=True)

if __name__=='__main__':
    main()
