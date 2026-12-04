"""Fresh lower finite-colour H9 upper bound and nonzero returned-reference pairing."""
from replay_formal import HERE, REPO
from replay_incoming import verify_minor
import gzip
import json
import pickle
import time

import mixed_incoming as m
from sp3_omega_replay import pair
from trace_descent import dimensions, highest_weights

WEIGHT=(1,1,5,2,2)

def main():
    before=time.monotonic()
    root=REPO/'algorithms/dual_singlets_20261118/sp3_omega'
    page=json.loads(gzip.decompress((root/'lowered.json.gz').read_bytes()))
    upper_page=json.loads(gzip.decompress((root/'target.json.gz').read_bytes()))
    dims=dimensions(WEIGHT,9,6,'Sp')
    assert dims=={0:642,2:4434,4:2218} and sum(dims.values())==7294
    print('Fresh lower character dimension',dims,flush=True)
    previous=highest_weights(WEIGHT,8)
    parents=[r for d in sorted(previous) for r in previous[d]]
    centre=highest_weights(WEIGHT,9)
    basis=[centre[int(d)][i] for d,frame in page['centre_frames'].items() for i in frame['minor_rows']]
    assert len(parents)==7299 and len(basis)==7294
    print('Lower bases rebuilt',len(parents),len(basis),flush=True)
    with (HERE/'lower_basis.pkl').open('wb') as out:
        pickle.dump({'previous':parents,'centre':basis},out)
    work=HERE/'lower_work';work.mkdir(exist_ok=True)
    library=m.library(work,6,m.P)
    incoming=verify_minor(parents,page['centre_frames'],9,page['incoming'],library,'lower incoming',WEIGHT)
    outgoing=verify_minor(basis,page['following_frames'],10,page['outgoing'],library,'lower outgoing',WEIGHT)
    with (HERE/'returned_rows.pkl').open('rb') as src:
        returned=pickle.load(src)
    reference_pairing=pair(returned['reference'],upper_page,library,2)
    assert reference_pairing==72
    with (HERE/'formal_rows.pkl').open('rb') as src:
        original=pickle.load(src)
    product_pairing=pair(original['correction'],page,library,2)
    assert product_pairing==0
    result={
        'source_commit':'9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9',
        'scope':'Fresh exact lower character calculation, every entry/determinant of the4336 and2957 minor witnesses, and nonzero pairing72 of the returned lowered reference. This closes the return-map injectivity assumption when combined with fresh upper omega cohomology and exact Q0-commuting substitutions.',
        'weight':WEIGHT,'length':9,
        'exact_character_dimensions_by_fermion_degree':dims,
        'exact_cochain_dimension':sum(dims.values()),
        'incoming_minor':incoming,'outgoing_minor':outgoing,
        'rational_cohomology_upper_bound':sum(dims.values())-incoming['order']-outgoing['order'],
        'returned_reference_pairing_mod_1000003':reference_pairing,
        'formal_product_correction_pairing_mod_1000003':product_pairing,
        'rational_cohomology_dimension':1,
        'elapsed_seconds':time.monotonic()-before,
    }
    assert result['rational_cohomology_upper_bound']==1
    (HERE/'lower_fresh_receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':
    main()
