#!/usr/bin/env python3
"""Lossless independence selection through fixed integer linear features.

Feature injectivity is NOT assumed. Independent feature images imply
independent full polynomial rows. Every selected full polynomial is retained,
and the final certificate uses an actual full-coordinate word minor.
"""
from functools import lru_cache
import argparse
import hashlib
from pathlib import Path
import time

import numpy as np
from flint import nmod_mat
import generate_blocks

native=generate_blocks.native


class FeatureRowSpace:
    width=256
    prime=1000003

    def __init__(self):
        self.basis={}
        self.rows=[]
        self._pivots=None

    @staticmethod
    @lru_cache(None)
    def features(word):
        data=hashlib.shake_256(b'symplectic-relation-linear-map-v1\0'+repr(word).encode('ascii')).digest(24)
        return tuple((int.from_bytes(data[i:i+4],'little')%256,
                      1+int.from_bytes(data[i+4:i+8],'little')%1000002)
                     for i in (0,8,16))

    def add(self,row):
        p=self.prime
        assert 3*len(row)*(p-1)**2<2**63
        vector=np.zeros(self.width,dtype=np.int64)
        indices=[];values=[]
        for word,coefficient in row.items():
            for index,weight in self.features(word):
                indices.append(index);values.append((int(coefficient)%p)*weight)
        np.add.at(vector,indices,np.asarray(values,np.int64))
        vector%=p
        for pivot in sorted(self.basis):
            coefficient=int(vector[pivot])
            if coefficient:
                vector=(vector-coefficient*self.basis[pivot])%p
        nonzero=np.flatnonzero(vector)
        if not len(nonzero):
            return False
        pivot=int(nonzero[0])
        self.basis[pivot]=vector*pow(int(vector[pivot]),-1,p)%p
        self.rows.append(row)
        self._pivots=None
        return True

    @property
    def pivots(self):
        if self._pivots is None:
            if not self.rows:
                self._pivots=[]
            else:
                matrix,words=native.sparse_matrix(self.rows)
                columns=native.pivots(nmod_mat(matrix.toarray().tolist(),self.prime))
                assert len(columns)==len(self.rows)
                self._pivots=[words[i] for i in columns]
        return self._pivots


def generate(rank,weight,length,output,limit=20000):
    start,cpu=time.monotonic_ns(),time.process_time_ns()
    original=generate_blocks.RowSpace
    try:
        generate_blocks.RowSpace=FeatureRowSpace
        result=generate_blocks.generate(rank,weight,length,output,limit)
    finally:
        generate_blocks.RowSpace=original
    result['selection']=dict(
        method='Three deterministic integer feature contributions per full trace word; feature rank is used only as a certified independence lower bound.',
        feature_dimension=FeatureRowSpace.width,
        feature_injectivity_assumed=False,
        final_minor_in_full_native_trace_coordinates=True,
        omitted_mathematical_directions=False,
        overflow_bound='3 * number_of_terms * (1000003-1)^2 < 2^63, checked for every candidate')
    result['source_sha256'][Path(__file__).name]=native.sha256(__file__)
    result['wall_ns']=time.monotonic_ns()-start
    result['cpu_ns']=time.process_time_ns()-cpu
    native.save_json(output,result)
    print({key:result[key] for key in ('passed','generated_relation_dimension','attempts','wall_ns','cpu_ns')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rank',type=int,default=3)
    p.add_argument('--weight',type=int,nargs=5,default=(3,3,5,0,0))
    p.add_argument('--length',type=int,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--limit',type=int,default=20000)
    a=p.parse_args()
    result=generate(a.rank,tuple(a.weight),a.length,a.out,a.limit)
    if not result['passed']:raise SystemExit(2)
