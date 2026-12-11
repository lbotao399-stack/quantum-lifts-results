"""Choose a cheaper injective coordinate frame by exact rational row operations."""
from fractions import Fraction
from hashlib import sha256
from math import factorial,prod
from collections import Counter
import argparse
import gzip
import json
from pathlib import Path

from flint import fmpq_mat


def orientation_bound(word):
    # Exact number of distinct literal permutations before cyclic/reversal
    # identification. This integer is only a cost ordering, never a proof
    # that any input word or parent can be omitted.
    return prod(factorial(sum(trace))//prod(factorial(n) for n in trace) for trace in word)


def run(source,out):
    data=json.loads(gzip.decompress(source.read_bytes()))
    assert data['status']=='complete_exact_flavour_frame'
    data['original_frame_sha256']=sha256(source.read_bytes()).hexdigest()
    basis=data['full_basis']
    new_coordinates=[]
    for block in data['blocks']:
        count=block['expected_kernel_dimension']
        if not count:
            continue
        rows={index:['0']*count for index in block['input_indices']}
        for column,values in enumerate(block['kernel']):
            for index,value in values:
                rows[index][column]=value
        selected=[]
        selected_rows=[]
        for index in sorted(rows,key=lambda index:(orientation_bound(basis[index]),index)):
            row=rows[index]
            if not any(Fraction(value) for value in row):
                continue
            if fmpq_mat(selected_rows+[row]).rank()>len(selected):
                selected.append(index)
                selected_rows.append(row)
                if len(selected)==count:
                    break
        assert len(selected)==count
        inverse=fmpq_mat(selected_rows).inv()
        transformed=fmpq_mat([rows[index] for index in block['input_indices']])*inverse
        positions={index:i for i,index in enumerate(block['input_indices'])}
        assert all(transformed[positions[index],column]==int(j==column)
                   for j,index in enumerate(selected) for column in range(count))
        block['original_free_coordinates']=block['free_coordinates']
        block['coordinate_change_matrix']=selected_rows
        block['free_coordinates']=selected
        block['kernel']=[[[index,str(transformed[i,column])]
                          for i,index in enumerate(block['input_indices']) if transformed[i,column]]
                         for column in range(count)]
        block['coordinate_orientation_bounds']=[orientation_bound(basis[index]) for index in selected]
        new_coordinates.extend(selected)
    data['frame_coordinates']=new_coordinates
    data['selection_rule']='Exact rank-greedy independent coordinate rows ordered by the full literal-permutation upper bound. No native words or quantum parents omitted.'
    data['code_sha256']['choose_frame.py']=sha256(Path(__file__).read_bytes()).hexdigest()
    data['complete_frame_literal_permutation_bound']=sum(orientation_bound(basis[index]) for index in new_coordinates)
    out.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode()+b'\n',mtime=0))
    print(json.dumps({'frame_dimension':len(new_coordinates),
                      'literal_permutation_bound':data['complete_frame_literal_permutation_bound'],
                      'maximum_coordinate_bound':max(orientation_bound(basis[index]) for index in new_coordinates)}))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    run(args.source,args.out)
