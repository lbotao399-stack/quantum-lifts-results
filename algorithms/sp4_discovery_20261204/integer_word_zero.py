#!/usr/bin/env python3
"""All bounded-CRT identities from one exact native integer-word evaluation.

No sampled zero is promoted to a polynomial identity: the same independently
certified injective frame and the unchanged whole-row integer bound are used.
Every listed CRT prime is actually checked.  Only repeated word contractions
are shared across primes; their signed integer values have a separate bound.
"""
from fractions import Fraction
import ctypes
import math
from pathlib import Path
import subprocess
import numpy as np
from scipy.sparse import csr_matrix
from construct_omega import native,algebra

HERE=Path(__file__).resolve().parent


def library(workdir,colours):
    path=Path(workdir)/f'integer_word_frame_{colours}.so'
    if not path.exists():
        subprocess.run(['c++','-O3','-std=c++17','-shared','-fPIC',f'-DTRACE_FRAME_MATRIX_SIZE={colours}',
                        str(HERE/'integer_word_frame.cpp'),'-o',str(path)],check=True)
    lib=ctypes.CDLL(str(path));lib.trace_frame_error.restype=ctypes.c_char_p
    lib.trace_frame_evaluate.argtypes=[ctypes.c_int]*5+[ctypes.c_void_p]*3+[ctypes.c_int]+[ctypes.c_void_p]*3
    lib.trace_frame_evaluate.restype=ctypes.c_int
    return lib


def normalized_frame(frame):
    return dict(frame,alphabet=[(a,b,tuple(t)) for a,b,t in frame['alphabet']])


def row_matrix(rows,words,prime):
    ids={word:i for i,word in enumerate(words)};entries=[];indices=[];starts=[0]
    for row in rows:
        for word,value in row.items():entries.append(int(value)%prime);indices.append(ids[word])
        starts.append(len(entries))
    assert max(np.diff(starts),default=0)*(prime-1)**2 < 2**63
    return csr_matrix((np.asarray(entries,np.int64),indices,starts),shape=(len(rows),len(words)))


def single_block(rows,degree,alphabet,samples,rank,length,primes,workdir,word_lib):
    words=sorted({word for row in rows for word in row})
    width=sum(len(keep) for _,_,keep in samples)
    if not words:return {'passed':True,'word_coordinates':0,'controls':0,'coordinates':len(rows)*width}
    assert all(sum(map(len,w))==length and native.nferm(w)==degree for w in words)
    word_bound=math.factorial(degree)*(4*rank)**length
    assert word_bound < 2**63
    matrices={p:row_matrix(rows,words,p) for p in primes}
    coordinates=0;controls=0
    for sample_index,(points,seed,keep) in enumerate(samples):
        frame=native.integer_frame(rank,points,degree,alphabet,seed,1000003)
        frame.L=frame.integer_letters
        assert all(np.max(np.abs(value),initial=0)<=2 for _,value in frame.L.values())
        outputs={p:np.zeros((len(rows),len(keep)),np.int64) for p in primes}
        for begin in range(0,len(words),3072):
            end=min(begin+3072,len(words))
            values=native.native_values(words[begin:end],frame,word_lib)
            assert int(np.max(np.abs(values),initial=0))<=word_bound
            coordinates+=int(values.size)
            if sample_index==0 and begin==0:
                indices=sorted(set(np.linspace(0,end-begin-1,min(8,end-begin),dtype=int)))
                for p in primes:
                    independent=native.integer_frame(rank,points,degree,alphabet,seed,p)
                    expected=independent.eval_words([words[begin+i] for i in indices],dtype=np.int64)
                    np.testing.assert_array_equal(values[indices]%p,expected);controls+=expected.size
            for p in primes:
                outputs[p]=(outputs[p]+matrices[p][:,begin:end]@(values[:,keep]%p))%p
        for p,value in outputs.items():
            if np.any(value):return {'passed':False,'failed_prime':p,'nonzero_residues':int(np.count_nonzero(value))}
    return {'passed':True,'word_coordinates':coordinates,'controls':controls,'coordinates':len(rows)*width,'word_absolute_bound':word_bound}


def certify_zero(rows,rank,length,degree,frame,workdir,*,label):
    integral,denominators=native.clear_rows(rows)
    bound=native.polynomial_bound(integral,rank,length,degree)
    if not any(integral):return {'passed':True,'label':label,'integer_absolute_bound':0,'crt_modulus':1,'checks':[],
                                'rows':len(rows),'denominators':denominators}
    primes=[];modulus=1
    for p in algebra.primes():
        primes.append(p);modulus*=p
        if modulus>2*bound:break
    lib=library(workdir,2*rank)
    blocks=frame['samples'].get('blocks') if isinstance(frame['samples'],dict) else None
    result=[]
    if blocks is not None:
        from sp3_blocks import skeleton
        for block in blocks:
            if not block['dimension']:continue
            key=tuple(tuple(v) for v in block['skeleton'])
            subset=[{w:v for w,v in row.items() if skeleton(w)==key} for row in integral]
            fixed=normalized_frame(block)
            result.append(single_block(subset,degree,fixed['alphabet'],fixed['samples'],rank,length,primes,workdir,lib))
    else:
        fixed=normalized_frame(frame)
        result.append(single_block(integral,degree,fixed['alphabet'],fixed['samples'],rank,length,primes,workdir,lib))
    failures=[r for r in result if not r['passed']]
    if failures:return dict(failures[0],label=label)
    count=sum(r['coordinates'] for r in result)
    assert count==len(rows)*frame['dimension']
    return {'passed':True,'label':label,'integer_absolute_bound':bound,'crt_modulus':modulus,
            'checks':[{'prime':p,'zero_coordinates':count} for p in primes],
            'rows':len(rows),'denominators':denominators,'complete_frame_dimension':frame['dimension'],
            'complete_frame_minor':frame['determinant'],'complete_frame_prime':frame['prime'],
            'backend':'one exact signed-integer native word replay and actual row checks at every listed CRT prime',
            'word_absolute_bound':math.factorial(degree)*(4*rank)**length,
            'integer_word_coordinates_evaluated_once':sum(r['word_coordinates'] for r in result),
            'independent_numpy_control_coordinates':sum(r['controls'] for r in result),
            'integer_backend_sha256':native.sha256(HERE/'integer_word_frame.cpp'),
            'integer_wrapper_sha256':native.sha256(Path(__file__))}
