"""Fresh rational nonexactness proof for the target omega, including the 952-cycle upper bound."""
from replay_formal import HERE, REPO
from replay_incoming import selected_coordinate_matrix, verify_minor
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
import json
import pickle
import time
import numpy as np
from flint import nmod_mat

import mixed_incoming as m
from dual633_pairing import integral
from mixed33_exact import apply
from sp3_omega_actions import signed_frame
from trace_descent import dimensions, evaluate, highest_weights

WEIGHT=(3,3,5,0,0)

def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))

def main():
    before=time.monotonic()
    root=REPO/'algorithms/dual_singlets_20261118/sp3_omega'
    previous,target,bounds,cycle=[read(root/name) for name in ('previous.json.gz','target.json.gz','boundary_bounds.json.gz','cycle.json.gz')]
    previous_dim=dimensions(WEIGHT,8,6,'Sp')
    target_dim=dimensions(WEIGHT,9,6,'Sp')
    assert sum(previous_dim.values())==2559 and sum(target_dim.values())==2689
    parents=highest_weights(WEIGHT,8)[3]
    assert len(parents)==2624
    images=[m.q(row) for row in parents]
    recipes=[dict(row) for row in bounds['independent_formal_cycles']]
    assert len(recipes)==952
    assert all(not apply(recipe,images) for recipe in recipes)
    closed=[apply(recipe,parents) for recipe in recipes]
    print('952 exact formal Q0 cycles rebuilt and checked',flush=True)
    work=HERE/'omega_work';work.mkdir(exist_ok=True)
    library=m.library(work,6,m.P)
    witness=bounds['finite_kernel_minor']
    table=selected_coordinate_matrix(closed,previous['centre_frames'],8,witness['columns'],library,WEIGHT)
    determinant=int(nmod_mat(table.tolist(),m.P).det())
    matrix_hash=hashlib.sha256(table.astype('<u4').tobytes()).hexdigest()
    assert determinant==witness['determinant']==348046
    assert matrix_hash==witness['minor_sha256']
    upper=sum(previous_dim.values())-len(closed)
    assert upper==1607
    print('Fresh rational boundary upper bound2559-952=1607; determinant',determinant,flush=True)
    source=highest_weights(WEIGHT,9)
    basis=[source[int(degree)][i] for degree,frame in target['centre_frames'].items() for i in frame['minor_rows']]
    omega=Counter()
    for i,text in cycle['cycle_basis_coefficients']:
        for word,value in basis[i].items():
            omega[word]+=Fraction(text)*value
    omega={w:c for w,c in omega.items() if c}
    assert len(omega)==4264
    selected=[images[i] for i in target['incoming']['rows']]
    all_values=selected_coordinate_matrix(selected+[omega],target['centre_frames'],9,list(range(2689)),library,WEIGHT)
    square=all_values[:-1,target['incoming']['columns']]
    boundary_det=int(nmod_mat(square.tolist(),m.P).det())
    assert boundary_det==target['incoming']['determinant']==624328
    assert hashlib.sha256(square.astype('<u4').tobytes()).hexdigest()==target['incoming']['minor_sha256']
    functional=np.asarray(target['representative']['target_functional'],np.int64)
    assert len(functional)*(m.P-1)**2<2**63
    values=all_values@functional%m.P
    assert not any(values[:-1]) and values[-1]==1
    print('Boundary rank1607, augmented rank1608; omega pairing1',flush=True)
    outgoing=verify_minor(basis,target['following_frames'],10,target['outgoing'],library,'upper target outgoing',WEIGHT)
    integer,denominator=integral(m.q(omega))
    frame=signed_frame(WEIGHT,10,240191)
    exact_values=evaluate([integer],frame,6,'Sp')[0]
    assert len(exact_values)==1281 and not any(exact_values)
    result={
        'source_commit':'9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9',
        'scope':'Fresh exact formal closure of all952 witnesses, finite-colour minor entries, exact characters, boundary/outgoing minors, separating functional checks, and1281-coordinate rational omega closure. Archived indices and rational coefficients are verified witnesses, not presumed outcomes.',
        'previous_character_dimensions':previous_dim,
        'target_character_dimensions':target_dim,
        'exact_formal_cycles_verified':len(closed),
        'finite_kernel_minor':{'order':952,'prime':m.P,'determinant':determinant,'matrix_sha256':matrix_hash},
        'rational_boundary_upper_bound':upper,
        'rational_boundary_lower_bound':1607,
        'boundary_minor_determinant':boundary_det,
        'omega_pairing_mod_1000003':int(values[-1]),
        'augmented_rank_lower_bound':1608,
        'outgoing_minor':outgoing,
        'omega_formal_terms':len(omega),
        'omega_formal_variation_terms':len(integer),
        'omega_variation_denominator':denominator,
        'exact_zero_coordinates':len(exact_values),
        'closure_frame_minors':{d:{'dimension':x['dimension'],'determinant_mod_prime':x['determinant_mod_prime']} for d,x in frame.items()},
        'rational_cohomology_dimension':2689-1607-outgoing['order'],
        'elapsed_seconds':time.monotonic()-before,
    }
    assert result['rational_cohomology_dimension']==1
    (HERE/'omega_fresh_receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    with (HERE/'omega_rows.pkl').open('wb') as out:
        pickle.dump({'omega':omega},out)
    print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':
    main()
