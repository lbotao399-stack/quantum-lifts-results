#!/usr/bin/env python3
"""Exact complete identity quotient without expanding every source lift.

The entire kernel and every homogeneous direction remain in identity-basis
coordinates. Only representatives of the final quotient are expanded.
"""
from collections import Counter
from fractions import Fraction
import argparse
import gzip
import json
import math
from pathlib import Path
import resource
import sys
import time

import numpy as np
from flint import fmpq, fmpq_mat, fmpz_mat, nmod_mat
from scipy.sparse import csr_matrix

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'algorithms/primitive_search_continuation_20261204'))
import identity_quotient as original
native=original.native


def rational_rows(matrix):
    return [{j:Fraction(str(matrix[i,j])) for j in range(matrix.ncols()) if matrix[i,j]}
            for i in range(matrix.nrows())]


def rational_matrix(rows):
    return fmpq_mat([[fmpq(value.numerator,value.denominator) if isinstance(value,Fraction) else value
                      for value in row] for row in rows])


def linear(rows, coefficients):
    """Sparse exact combinations with an explicit signed-int64 overflow bound."""
    integers,denominators=native.clear_rows(coefficients)
    biggest=max((max(map(abs,row.values()),default=0) for row in integers),default=0)
    rowbig=max((max(map(abs,row.values()),default=0) for row in rows),default=0)
    maximum_terms=max(map(len,integers),default=0)
    bound=maximum_terms*biggest*rowbig
    if bound>=2**63 or any(Fraction(value).denominator!=1 for row in rows for value in row.values()):
        return [native.combine(rows,row) for row in coefficients],dict(route='arbitrary_precision',bound=str(bound))
    matrix,words=native.sparse_matrix(rows)
    aa=[];ii=[];pp=[0]
    for row in integers:
        for index,value in row.items():
            aa.append(value);ii.append(index)
        pp.append(len(aa))
    left=csr_matrix((np.asarray(aa,np.int64),ii,pp),shape=(len(coefficients),len(rows)))
    product=left@matrix
    product.eliminate_zeros()
    answer=[]
    for i,denominator in enumerate(denominators):
        answer.append({words[int(j)]:Fraction(int(value),denominator)
                       for j,value in zip(product[i].indices,product[i].data) if value})
    return answer,dict(route='bounded_exact_int64',bound=str(bound),entries=int(product.nnz))


def read_pfaffian(path,rank,weight,length):
    x=json.loads(gzip.decompress(path.read_bytes()))
    assert x['passed'] and x['rank']==rank and x['weight']==list(weight) and x['length']==length
    rows=[{native.decoded(word):int(value) for value,word in row} for row in x['relations']]
    pivots=[native.decoded(word) for word in x['minor']['coordinate_words']]
    assert len(rows)==x['required_relation_dimension']==len(pivots)
    return x,rows,pivots


def run(work,middle_path,target_path,output,centre=9,rank=3,projection_path=None):
    start,cpu=time.monotonic_ns(),time.process_time_ns()
    output.mkdir(parents=True,exist_ok=True)
    middle=original.load(work/f'formal-Y{centre}.pkl.gz')
    weight=middle['weight']
    incoming=json.loads((work/f'formal-rank-Y{centre-1}.json').read_text())
    outgoing=json.loads((work/f'formal-rank-Y{centre}.json').read_text())
    assert incoming['rank']+outgoing['rank']==len(middle['rows'])
    source_record,source_relations,_=read_pfaffian(middle_path,rank,weight,centre)
    target_record,target_relations,target_pivots=read_pfaffian(target_path,rank,weight,centre+1)
    if projection_path is not None:
        projection=original.load(projection_path)
        # Cache reuse is explicit in the receipt and is never a cold-run claim.
        assert len(projection['residuals'])==len(projection['preimages'])==len(target_relations)
        assert all(set(row).issubset(range(len(middle['rows'])))
                   for row in projection['preimages'])
        expected,_=linear(middle['images'],projection['preimages'])
        for relation,residual,image in zip(target_relations,projection['residuals'],expected):
            actual=Counter(relation)
            for word,value in image.items():actual[word]-=value
            assert {word:value for word,value in actual.items() if value}==residual
        image_words=sorted({word for row in middle['images'] for word in row})
        pivot_words={image_words[index] for index in outgoing['columns']}
        assert len(pivot_words)==outgoing['rank']
        assert all(not pivot_words.intersection(row) for row in projection['residuals'])
    else:
        projection=original.project_images(middle,outgoing,target_relations,output)
    residuals,denominators=native.clear_rows(projection['residuals'])
    residual_matrix,_=native.sparse_matrix(residuals)
    kernel,dimension=fmpz_mat(residual_matrix.toarray().T.tolist()).nullspace()
    complete_kernel=[{i:Fraction(int(kernel[i,j])*denominators[i])
                      for i in range(len(target_relations)) if kernel[i,j]}
                     for j in range(dimension)]
    # Solve coordinates of every Q0(source identity) in the COMPLETE target
    # identity basis. The omitted-coordinate equality is checked exactly.
    source_images=[native.q(row) for row in source_relations]
    square=fmpq_mat([[row.get(word,0) for word in target_pivots] for row in target_relations])
    rhs=fmpq_mat([[row.get(word,0) for word in target_pivots] for row in source_images])
    source_coordinates=rational_rows(square.transpose().solve(rhs.transpose()).transpose())
    reconstructed,bounds=linear(target_relations,source_coordinates)
    assert reconstructed==source_images
    coordinate_rows=source_coordinates+complete_kernel
    integral,_=native.clear_rows(coordinate_rows)
    width=len(target_relations)
    dense=[[row.get(i,0) for i in range(width)] for row in integral]
    selected=native.pivots(nmod_mat(dense,1000003).transpose())
    chosen=[i-len(source_coordinates) for i in selected if i>=len(source_coordinates)]
    exact_image_rank=int(fmpz_mat(dense[:len(source_coordinates)]).rank())
    assert exact_image_rank+len(chosen)==dimension
    # Every homogeneous identity image lies in the full kernel. Establish
    # this using the exact rational residual map, not only modular ranks.
    projected_images,_=linear(residuals,[{i:value/denominators[i] for i,value in row.items()}
                                      for row in source_coordinates])
    assert all(not row for row in projected_images)
    selected_kernel=[complete_kernel[i] for i in chosen]
    preimages=[native.combine(projection['preimages'],row) for row in selected_kernel]
    cycles,cycle_bounds=linear(middle['rows'],preimages)
    defects,defect_bounds=linear(target_relations,selected_kernel)
    assert [native.q(row) for row in cycles]==defects
    # A dual is first solved on identity coordinates, then extended by the
    # explicit inverse minor to a functional on the full universal trace bank.
    image_independent=native.pivots(nmod_mat(dense[:len(source_coordinates)],1000003).transpose())
    decisive=[source_coordinates[i] for i in image_independent]+selected_kernel
    decisive_dense=[[row.get(i,0) for i in range(width)] for row in decisive]
    pivot_columns=native.pivots(nmod_mat([[int(x.numerator)*pow(x.denominator,-1,1000003)%1000003 if isinstance(x,Fraction) else x for x in row] for row in decisive_dense],1000003))
    dual_square=rational_matrix([[row[i] for i in pivot_columns] for row in decisive_dense])
    dual_rhs=fmpq_mat(len(decisive),len(chosen))
    for j in range(len(chosen)):dual_rhs[exact_image_rank+j,j]=1
    solution=dual_square.solve(dual_rhs)
    coordinate_duals=[];trace_duals=[]
    for j in range(len(chosen)):
        values={pivot_columns[i]:Fraction(str(solution[i,j])) for i in range(len(pivot_columns)) if solution[i,j]}
        assert all(sum(values.get(k,0)*v for k,v in row.items())==0 for row in source_coordinates)
        assert [sum(values.get(k,0)*v for k,v in row.items()) for row in selected_kernel]==[int(i==j) for i in range(len(chosen))]
        coordinate_duals.append(values)
        trace_column=square.solve(rational_matrix([[values.get(i,0)] for i in range(width)]))
        trace_duals.append({target_pivots[i]:Fraction(str(trace_column[i,0])) for i in range(width) if trace_column[i,0]})
    for j,dual in enumerate(trace_duals):
        assert all(sum(dual.get(word,0)*value for word,value in row.items())==0 for row in source_images)
        assert [sum(dual.get(word,0)*value for word,value in row.items()) for row in defects]==[int(i==j) for i in range(len(chosen))]
    result=dict(passed=True,group=f'Sp({rank})',weight=list(weight),centre_length=centre,
                formal_dimensions={'centre':len(middle['rows'])},finite_centre_dimension=source_record['native_dimension'],
                stable_incoming_rank=incoming['rank'],stable_outgoing_rank=outgoing['rank'],
                source_identity_dimension=len(source_relations),target_identity_dimension=len(target_relations),
                complete_target_identity_intersection=dimension,source_identity_image_rank=exact_image_rank,
                complete_finite_cohomology_dimension=len(chosen),complete_fortuitous_quotient_dimension=len(chosen),
                retained_kernel_coordinate_rows=len(complete_kernel),retained_homogeneous_identity_rows=len(source_coordinates),
                expanded_final_representatives=len(cycles),cycle_terms=list(map(len,cycles)),
                primitive_family_or_lift_claim=False,exact_overflow_bounds=[bounds,cycle_bounds,defect_bounds],
                used_projection_checkpoint=projection_path is not None,
                cached_projection_equations_and_pivot_vanishing_checked=projection_path is not None,
                code_sha256=native.sha256(__file__),
                wall_ns=time.monotonic_ns()-start,cpu_ns=time.process_time_ns()-cpu,
                max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    input_paths=[middle_path,target_path,work/f'formal-Y{centre}.pkl.gz',
                 work/f'formal-rank-Y{centre-1}.json',work/f'formal-rank-Y{centre}.json']
    if projection_path is not None:input_paths.append(projection_path)
    packet=dict(result=result,complete_kernel=complete_kernel,complete_source_image_coordinates=source_coordinates,
                selected_kernel_indices=chosen,source_preimage_coefficients=preimages,cycles=cycles,defects=defects,
                identity_coordinate_duals=coordinate_duals,trace_duals=trace_duals,
                input_sha256={str(p):native.sha256(p) for p in input_paths})
    original.dump(output/'compressed-certificate.pkl.gz',packet)
    native.save_json(output/'result.json',result)
    print(json.dumps(result),flush=True)
    return packet


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--middle',type=Path,required=True)
    p.add_argument('--target',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--centre',type=int,default=9)
    p.add_argument('--rank',type=int,default=3)
    p.add_argument('--projection',type=Path)
    a=p.parse_args()
    run(a.work,a.middle,a.target,a.output,a.centre,a.rank,a.projection)
