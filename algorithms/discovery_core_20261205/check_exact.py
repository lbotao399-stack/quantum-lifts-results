#!/usr/bin/env python3
"""Independent dense integer rank/determinant checks of exact sparse elimination."""
import json
import random
import tempfile
import numpy as np
from scipy.sparse import csr_matrix
from flint import fmpz_mat
import exact_rank

def run():
    rng=random.Random(202612051);checked=0
    with tempfile.TemporaryDirectory(prefix='exact-schur-check-') as work:
        binary=exact_rank.executable(work)
        cases=[np.zeros((0,0),dtype=np.int64),np.zeros((3,7),dtype=np.int64),
               np.array([[0,2,3],[4,5,6],[8,10,12]],dtype=np.int64),
               np.array([[1,1,0],[0,1,1],[1,2,1]],dtype=np.int64),
               np.array([[1000003,0],[0,1]],dtype=np.int64)]
        for _ in range(40):
            n,m=rng.randrange(1,30),rng.randrange(1,30)
            cases.append(np.array([[rng.randint(-9,9) if rng.random()<0.35 else 0
                                   for _ in range(m)] for _ in range(n)],dtype=np.int64))
        for array in cases:
            record=exact_rank.exact_minor(csr_matrix(array),binary,work)
            matrix=fmpz_mat(array.tolist());assert record['completed'] and record['exact_rank']==matrix.rank()
            minor=array[np.ix_(record['rows'],record['columns'])]
            determinant=fmpz_mat(minor.tolist()).det() if record['rows'] else 1
            assert str(determinant)==record['determinant'];checked+=1
    return {'passed':True,'complete_rational_rank_and_integer_minor_comparisons':checked,
            'independent_oracle':'FLINT fmpz_mat rank and exact original-minor determinant',
            'includes_prime_divisible_pivot':True}

if __name__=='__main__':print(json.dumps(run(),sort_keys=True),flush=True)
