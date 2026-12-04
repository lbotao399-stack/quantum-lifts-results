"""Freshly reconstruct two minor witnesses proving the entire incoming d1 source vanishes."""
from replay_formal import HERE, REPO
import gzip
import hashlib
import json
import time
import numpy as np
from flint import nmod_mat

import mixed_incoming as m
from dual_charge_bands import coordinates
from trace_descent import dimensions, highest_weights

WEIGHT=(0,0,6,3,3)

def selected_coordinate_matrix(rows,frames,length,columns,library,weight=WEIGHT):
    alphabet=sorted({l for content in m.contents(weight,length) for l in content})
    wanted=set(columns)
    assert columns==sorted(wanted)
    offset=0
    pieces=[]
    for degree,record in frames.items():
        selected=[]
        for points,seed,keep in record['samples']:
            subset=[k for j,k in enumerate(keep) if offset+j in wanted]
            offset+=len(keep)
            if subset:
                selected.append((points,seed,subset))
        if selected:
            pieces.append(coordinates(rows,int(degree),alphabet,selected,6,'Sp',library,2))
    result=np.column_stack(pieces)
    assert result.shape==(len(rows),len(columns))
    return result

def verify_minor(rows,frames,length,record,library,label,weight=WEIGHT):
    images=[m.q(rows[i]) for i in record['rows']]
    table=selected_coordinate_matrix(images,frames,length,record['columns'],library,weight)
    digest=hashlib.sha256(table.astype('<u4').tobytes()).hexdigest()
    determinant=int(nmod_mat(table.tolist(),m.P).det())
    assert determinant==record['determinant']!=0
    assert digest==record['minor_sha256']
    print(label,'fresh determinant',determinant,'rank lower bound',len(images),flush=True)
    return {'order':len(images),'prime':m.P,'determinant':determinant,'matrix_sha256':digest,'matches_archived_matrix_sha256':True}

def main():
    before=time.monotonic()
    path=REPO/'algorithms/dual_singlets_20261118/sp3_omega/lowered_source.json.gz'
    page=json.loads(gzip.decompress(path.read_bytes()))
    assert page['weight']==list(WEIGHT) and page['length']==9
    dims=dimensions(WEIGHT,9,6,'Sp')
    assert sum(dims.values())==1861
    print('Independent exact character dimensions',dims,flush=True)
    by_degree=highest_weights(WEIGHT,8)
    parents=[r for d in sorted(by_degree) for r in by_degree[d]]
    centre=highest_weights(WEIGHT,9)
    basis=[centre[int(d)][i] for d,frame in page['centre_frames'].items() for i in frame['minor_rows']]
    assert len(basis)==1861
    work=HERE/'incoming_work';work.mkdir(exist_ok=True)
    library=m.library(work,6,m.P)
    incoming=verify_minor(parents,page['centre_frames'],9,page['incoming'],library,'incoming')
    outgoing=verify_minor(basis,page['following_frames'],10,page['outgoing'],library,'outgoing')
    assert incoming['order']+outgoing['order']==sum(dims.values())
    result={
        'source_commit':'9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9',
        'scope':'Every entry and determinant of the two witness minors was freshly rebuilt. Historical pivot/sample indices are only witness choices. Exact character dimension plus exact Q0 nilpotence turns their modular nonzero determinants into a rational acyclicity proof.',
        'source_weight':WEIGHT,'source_length':9,
        'exact_character_dimensions_by_fermion_degree':dims,
        'exact_cochain_dimension':sum(dims.values()),
        'incoming_minor':incoming,'outgoing_minor':outgoing,
        'rational_cohomology_dimension':0,
        'higher_incoming_orders_excluded_by_negative_Taylor_powers':True,
        'higher_incoming_source_Taylor_exponents':'(1-r,1-r) for r>=2',
        'elapsed_seconds':time.monotonic()-before,
    }
    (HERE/'incoming_fresh_receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':
    main()
