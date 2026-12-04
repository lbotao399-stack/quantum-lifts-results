#!/usr/bin/env python3
"""Independent finite-field rank/minor checks, including cancellations and cores."""
from pathlib import Path
import json
import random
import tempfile
import numpy as np
from scipy.sparse import csr_matrix
from flint import nmod_mat
import sparse_rank


def run():
    rng = random.Random(20261205)
    counts = 0
    with tempfile.TemporaryDirectory(prefix="schur-check-") as work:
        binary = sparse_rank.executable(work)
        for prime in (2, 101, 1000003):
            cases = [np.zeros((0,0),dtype=np.int64), np.zeros((3,7),dtype=np.int64),
                     np.array([[0,2,3],[4,5,6],[8,10,12]],dtype=np.int64),
                     np.array([[1,1,0],[0,1,1],[1,2,1]],dtype=np.int64)]
            for _ in range(12):
                n,m=rng.randrange(1,20),rng.randrange(1,25)
                cases.append(np.array([[rng.randint(-9,9) if rng.random()<0.25 else 0
                                        for _ in range(m)] for _ in range(n)],dtype=np.int64))
            for array in cases:
                for cap in (0,1,20):
                    record=sparse_rank.schur_minor(csr_matrix(array),prime,binary,work,cap)
                    expected=nmod_mat(array.tolist(),prime).rank()
                    assert record['rank']==expected
                    minor=array[np.ix_(record['rows'],record['columns'])]
                    determinant=int(nmod_mat(minor.tolist(),prime).det()) if expected else 1
                    assert determinant==record['determinant']
                    counts+=1
    return {'passed':True,'complete_matrix_comparisons':counts,
            'independent_oracle':'FLINT dense rank and determinant on the original matrix',
            'includes':['empty and zero maps','modular cancellation','dependent rows',
                        'sparse-only completion','forced Schur core','characteristic two']}


if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True),flush=True)
