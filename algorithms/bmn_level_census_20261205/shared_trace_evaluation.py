"""Evaluate each distinct native multitrace once per field assignment and fermion degree."""
from copy import copy
from tempfile import TemporaryFile

import numpy as np
from scipy.sparse import csc_matrix

from compressed_images import compiled, make_frame
from review_compressed import literal_trace_evaluator


def coefficient_blocks(selected, words, row_count, prime):
    where = {w:j for j,w in enumerate(words)}
    nnz = sum(len(e) for _,e in selected)
    ii, jj = np.empty(nnz,dtype=np.int32), np.empty(nnz,dtype=np.int32)
    cc = np.empty(nnz,dtype=np.int64)
    pos = 0
    for i,e in selected:
        for w,c in e.items():
            j = where.get(w)
            if j is not None and c % prime:
                ii[pos], jj[pos], cc[pos] = i, j, c % prime
                pos += 1
    coefficients = csc_matrix((cc[:pos], (ii[:pos],jj[:pos])), shape=(row_count,len(words)))
    del ii, jj, cc, where
    return sparse_blocks(coefficients)


def sparse_blocks(coefficients):
    batches = []
    for first in range(0,coefficients.shape[1],384):
        last = min(first+384, coefficients.shape[1])
        block = coefficients[:,first:last]
        active = np.unique(block.indices)
        batches.append((first,last,active,block.tocsr()[active]))
    return batches


def evaluate(group, prime, width, rows, table, classes, libraries, symbolic=False):
    from fortuity.bmn.words import content

    def prepare(degree):
        selected = [(i,e) for i,src,e in rows if src is None or abs(src-degree)==1]
        words = sorted({w for _,e in selected for w in e})
        if symbolic:
            words = [w for w in words if sum(content(w)[3:6]) == degree]
        return words, coefficient_blocks(selected, words, len(rows), prime)

    return evaluate_prepared(group, prime, width, len(rows), table, classes, libraries, prepare, symbolic)


def evaluate_prepared(group, prime, width, count, table, classes, libraries, prepare, symbolic, packed=False):
    if packed and count*width*2 >= 128*1024**2:
        with TemporaryFile() as backing:
            joint = np.memmap(backing, dtype=np.uint16, shape=(count,width), mode="w+")
    else:
        joint = np.zeros((count,width), dtype=np.uint16)
    offset = total = controls = 0
    for spec in table:
        degree, k, keep = spec["degree"], spec["k"], spec["keep"]
        frame = make_frame(classes, group, degree, spec["points"], k, spec["seed"], prime)
        if not 0 < keep <= min(frame.ncols, width):
            raise ValueError("Invalid joint evaluation width")
        rng = np.random.Generator(np.random.PCG64(spec["seed"]+117))
        destination = (offset+rng.permutation(keep)) % width
        offset += keep
        words, batches = prepare(degree)
        for start in range(0,frame.P,24):
            stop = min(start+24,frame.P)
            cols = destination[start*frame.cpp:stop*frame.cpp]
            if not len(cols):
                break
            part = copy(frame)
            part.P = stop-start
            part.ncols = part.P*frame.cpp
            part.L = {l:(odd,arr[start:stop]) for l,(odd,arr) in frame.L.items()}
            native = (literal_trace_evaluator(part,group,libraries,packed=packed) if symbolic
                      else compiled(libraries,group,prime,part,degree))
            # Adjacent batches share matrix-trace prefixes. Preserve the original
            # 384-word blocks for the integer sums and independent control points.
            span = max(1, min(8, 2000000//(384*part.ncols))) if packed else 1
            for j in range(0, len(batches), span):
                group_batches = batches[j:j+span]
                begin, end = group_batches[0][0], group_batches[-1][1]
                joined = native(words[begin:end])
                for first,last,indices,block in group_batches:
                    values = joined[first-begin:last-begin]
                    if symbolic and start==0:
                        sample = words[first]
                        if packed:
                            sample = tuple(tuple(i-1 for i in tr) for tr in sample[:-1].split(bytes(1)))
                        check = part.eval_words([sample], dtype=np.int64)
                        if not np.array_equal(check[0],values[0]):
                            raise ArithmeticError("Independent exterior trace evaluation differs")
                        controls += check.size
                    index = np.ix_(indices,cols)
                    joint[index] = (joint[index]+block @ values[:,:len(cols)]) % prime
                    total += values.size
        print(group,degree,total,flush=True)
    return joint,total,controls
