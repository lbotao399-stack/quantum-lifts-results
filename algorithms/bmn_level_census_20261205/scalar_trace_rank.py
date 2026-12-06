"""Evaluate odd scalar boundary witnesses in the seven-dimensional G2 representation."""
import argparse
import ctypes
from hashlib import sha256
import json
from pathlib import Path
import random
import sys

import numpy as np

from panel_minor import panel_minor

PRIME = 251


def scalar_basis(repository):
    drivers = repository/"algorithms/bmn_rank_certificates_20261117/runtime/work/sp3-native.nosync"
    sys.path.insert(0,str(drivers))
    import sp_environment
    from g2_full_classical_screen_v1 import g2_basis
    return g2_basis()


def assignments(basis, points, seed):
    rng = np.random.Generator(np.random.PCG64(seed))
    coefficients = rng.integers(PRIME,size=(points,3,len(basis)),dtype=np.int64)
    return np.asarray((coefficients @ basis.reshape(14,49)).reshape(points,3,7,7) % PRIME,dtype=np.uint16)


def cyclic(word):
    best = min(word[i:]+word[:i] for i in range(len(word)))
    rev = word[::-1]
    back = min(rev[i:]+rev[:i] for i in range(len(word)))
    if len(word)%2 and best==back:
        return ()
    return min(best,back)


def partitions(n, start=2):
    if n==0:
        yield ()
    for first in range(start,n+1):
        for tail in partitions(n-first,first):
            yield (first,*tail)


def recipes(weight, target, seed):
    rng = random.Random(seed)
    letters = [x for x,count in enumerate(weight) for _ in range(count)]
    parts = list(partitions(len(letters)))
    result = {}
    for _ in range(100*target):
        sizes = rng.choice(parts)
        rng.shuffle(letters)
        i=0
        traces = []
        for n in sizes:
            w = cyclic(tuple(letters[i:i+n]))
            if not w:
                break
            traces.append(w)
            i+=n
        else:
            result[tuple(sorted(traces))] = True
            if len(result)==target:
                break
    return list(result)


def evaluate(library, letters, words):
    # Matrices are skew. Reverse the second half of each trace to reduce its
    # contraction to the entrywise product of two cached word matrices.
    traces = sorted({tr for w in words for tr in w})
    index = {tr:i for i,tr in enumerate(traces)}
    nodes = {():0}
    parent,letter = [-1],[-1]
    def locate(word):
        if word not in nodes:
            prev = locate(word[:-1])
            nodes[word] = len(nodes)
            parent.append(prev)
            letter.append(word[-1])
        return nodes[word]
    first,second,signs = [],[],[]
    for trace in traces:
        middle = len(trace)//2
        first.append(locate(trace[:middle]))
        second.append(locate(trace[middle:][::-1]))
        signs.append((-1)**(len(trace)-middle))
    offsets,factors = [0],[]
    for w in words:
        factors.extend(index[tr] for tr in w)
        offsets.append(len(factors))
    table = [np.asarray(x,dtype=np.int32) for x in (parent,letter,first,second,signs,offsets,factors)]
    u16 = np.ctypeslib.ndpointer(dtype=np.uint16,flags="C_CONTIGUOUS")
    i32 = np.ctypeslib.ndpointer(dtype=np.int32,flags="C_CONTIGUOUS")
    native = ctypes.CDLL(str(library)).scalar_values
    native.argtypes = [ctypes.c_int,u16,ctypes.c_int,i32,i32,ctypes.c_int,i32,i32,i32,ctypes.c_int,i32,i32,u16]
    native.restype = ctypes.c_int
    output = np.empty((len(words),len(letters)),dtype=np.uint16)
    code = native(len(letters),letters,len(nodes),*table[:2],len(traces),*table[2:5],
                  len(words),*table[5:],output)
    if code:
        raise RuntimeError(f"Native evaluation rejected the plan with code {code}")
    return output


def run(repository, library, weight, count, points, seed, out, raw=None):
    basis,receipt = scalar_basis(repository)
    letters = assignments(basis,points,seed)
    words = recipes(weight,count,seed)
    if not words:
        raise ValueError("The sampling window contains no nonzero odd scalar traces")
    values = evaluate(library,letters,words)
    if raw:
        np.save(raw,values,allow_pickle=False)
    print("evaluated",values.shape,flush=True)
    rows,columns,det = panel_minor(values,PRIME)
    selected = values[rows]
    result = dict(group="G2",weight=weight,spin=0,prime=PRIME,seed=seed,points=points,
                  candidate_count=len(words),basis=receipt,rank_lower=len(rows),determinant=det,
                  witnesses=[words[i] for i in rows],evaluation_columns=columns,
                  evaluation_sha256=sha256(selected.astype("<u2").tobytes()).hexdigest())
    out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print("rank",len(rows),"determinant",det,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("repository","library","out"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--weight",nargs=3,type=int,required=True)
    p.add_argument("--count",type=int,required=True)
    p.add_argument("--points",type=int,required=True)
    p.add_argument("--seed",type=int,default=120630)
    p.add_argument("--raw",type=Path)
    a=p.parse_args()
    if min(a.weight)<0 or sum(a.weight)%2!=1 or min(a.count,a.points)<1:
        p.error("Supply a nonnegative odd-degree weight and positive sizes")
    run(a.repository.resolve(),a.library.resolve(),a.weight,a.count,a.points,a.seed,a.out,a.raw)
