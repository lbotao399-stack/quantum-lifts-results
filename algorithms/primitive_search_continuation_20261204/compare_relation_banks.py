#!/usr/bin/env python3
"""Compare Pfaffian relations to independently reconstructed native identities.

Every row in each available complete native jet block is compared over Q.
The check does not import the Pfaffian generator or its projector.
"""
from __future__ import annotations

from fractions import Fraction
import argparse
import gzip
import json
from pathlib import Path
import pickle
import sys
import time

from flint import fmpq_mat, nmod_mat

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"algorithms/native_solver_20261204"))
import sp3_native as native
from sp3_blocks import skeleton


def compare(pfaffian,directory,output):
    started=time.monotonic_ns()
    bank=json.loads(gzip.decompress(pfaffian.read_bytes()))
    assert bank["passed"]
    polynomials=[{native.decoded(word):Fraction(value) for value,word in row}
                 for row in bank["relations"]]
    by_skeleton={}
    for i,row in enumerate(polynomials):
        keys={skeleton(word) for word in row}
        assert len(keys)==1
        by_skeleton.setdefault(next(iter(keys)),[]).append(i)
    records=[]
    for path in sorted(directory.glob(f'relations-Y{bank["length"]}-block*.pkl.gz')):
        data=pickle.loads(gzip.decompress(path.read_bytes()))
        assert data["proof"]["passed"]
        ids=by_skeleton.get(data["skeleton"],[])
        integral,denominators=native.clear_rows(data["polynomials"])
        matrix,words=native.sparse_matrix(integral)
        pivots=native.pivots(nmod_mat(matrix.toarray().tolist(),1000003))
        assert len(pivots)==len(integral)
        selected_words=[words[j] for j in pivots]
        square=fmpq_mat([[row.get(word,0) for word in selected_words] for row in integral])
        rhs=fmpq_mat([[str(polynomials[i].get(word,0)) for i in ids] for word in selected_words])
        solution=square.transpose().solve(rhs)
        coefficients=[]
        for column,index in enumerate(ids):
            row={i:Fraction(str(solution[i,column])) for i in range(len(integral))
                 if solution[i,column]}
            assert native.combine(integral,row)==polynomials[index]
            coefficients.append([[i,str(value)] for i,value in sorted(row.items())])
        tested=nmod_mat([[int(polynomials[i].get(word,0)) for word in selected_words] for i in ids],1000003)
        assert tested.rank()==len(integral)
        records.append(dict(block=data["block"],native_dimension=data["frame"]["dimension"],
                            relation_dimension=len(integral),pfaffian_indices=ids,
                            all_polynomial_coefficients_equal_over_Q=True,
                            coefficient_rows=coefficients,native_row_denominators=denominators,
                            native_bank_sha256=native.sha256(path)))
    assert records
    receipt=dict(passed=True,scope="Complete equality over Q on every listed native jet block only",
                 rank=bank["rank"],weight=bank["weight"],length=bank["length"],
                 pfaffian_bank_sha256=native.sha256(pfaffian),blocks=records,
                 independently_compared_relation_dimension=sum(r["relation_dimension"] for r in records),
                 all_other_blocks_decided_by_this_check=False,
                 no_pfaffian_generator_imported=True,elapsed_ns=time.monotonic_ns()-started,
                 code_sha256=native.sha256(__file__))
    native.save_json(output,receipt)
    print(json.dumps({key:value for key,value in receipt.items() if key!="blocks"}),flush=True)
    return receipt


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pfaffian",type=Path,required=True)
    parser.add_argument("--native-banks",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    compare(args.pfaffian,args.native_banks,args.output)
