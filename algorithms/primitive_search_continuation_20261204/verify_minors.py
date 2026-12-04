#!/usr/bin/env python3
"""Replay each decisive full formal-map minor without rerunning elimination."""
import argparse
import gzip
import json
from pathlib import Path
import pickle
import sys
import time

import numpy as np
from flint import nmod_mat

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"algorithms/native_solver_20261204"))
import sp3_native as native


def verify(work,output,lengths):
    started=time.monotonic_ns()
    checks=[]
    for length in lengths:
        source=work/f"formal-Y{length}.pkl.gz"
        rank_path=work/f"formal-rank-Y{length}.json"
        data=pickle.loads(gzip.decompress(source.read_bytes()))
        record=json.loads(rank_path.read_text())
        assert native.sha256(source)==record["source_sha256"]
        rows,columns=record["rows"],record["columns"]
        assert len(rows)==len(set(rows))==len(columns)==len(set(columns))==record["rank"]
        matrix,words=native.sparse_matrix(data["images"])
        selected_words={words[j] for j in columns}
        offset,product=0,1
        determinants=[]
        for block in record["components"]:
            rank=block["rank"]
            ii=rows[offset:offset+rank]
            jj=columns[offset:offset+rank]
            allowed={words[j] for j in jj}
            for i in ii:
                assert set(data["images"][i]).intersection(selected_words).issubset(allowed)
            determinant=int(nmod_mat(matrix[np.ix_(ii,jj)].toarray().tolist(),record["prime"]).det())
            assert determinant==block["determinant"] and determinant
            product=product*determinant%record["prime"]
            determinants.append(determinant)
            offset+=rank
        assert offset==record["rank"] and product==record["determinant"]
        check=dict(length=length,rank_lower_bound=record["rank"],
                   block_determinants=determinants,global_determinant=product,
                   complete_off_block_zero_check=True,
                   source_sha256=native.sha256(source),rank_record_sha256=native.sha256(rank_path))
        checks.append(check)
        print(json.dumps({key:value for key,value in check.items() if key!="block_determinants"}),flush=True)
    result=dict(passed=True,checks=checks,elapsed_ns=time.monotonic_ns()-started,
                checker_sha256=native.sha256(__file__),
                prerequisite="The complete formal basis and all literal images are independently verified by verify_formal.py.")
    native.save_json(output,result)
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--lengths",type=int,nargs="+",default=[10,11,12])
    args=parser.parse_args()
    verify(args.work,args.output,args.lengths)
