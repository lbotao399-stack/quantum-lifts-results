"""Native one-marked (4,3,3,1) traces in a common open-colour frame."""
import argparse
from collections import Counter
from functools import cache
from itertools import combinations
import json
from pathlib import Path
import random

from flint import nmod_mat
import numpy as np
from scipy.sparse import csr_matrix

from trace_boundaries import HERE, assignment, assignments, generators, independent, necklace, partitions

P = 1009
PAIRS = tuple(combinations(range(4), 2))
SEEDS = (20261205000, 20261205001, 20261205002)
HEIGHTS = (4,3,3,1)


def source_recipes(per_case):
    rng = random.Random(20261205315)
    for lengths in partitions(10,2):
        for marked in sorted(set(lengths)):
            others = list(lengths)
            others.remove(marked)
            for _ in range(per_case):
                slots = list(range(11))
                rng.shuffle(slots)
                first = [(slots[0],slots[1])]+[(i,) for i in slots[2:marked+1]]
                at = marked+1
                traces = [tuple(first)]
                for n in others:
                    traces.append(tuple((i,) for i in slots[at:at+n]))
                    at += n
                yield tuple(traces)


def expansion(recipe):
    words = [tuple(s[0] for s in tr) for tr in recipe[1:]]
    marked = recipe[0]
    (u,v), *tail = marked
    tail = tuple(t[0] for t in tail)
    result = Counter()
    for indices, phase in assignments(HEIGHTS):
        i,j = indices[u],indices[v]
        if i == j:
            continue
        if i > j:
            phase = -phase
            i,j = j,i
        open_word = tuple(indices[t] for t in tail)
        backward = open_word[::-1]
        reflection = (-1)**len(marked)
        if open_word == backward and reflection == -1:
            continue
        if backward < open_word:
            open_word = backward
            phase *= reflection
        factors = []
        for word in words:
            factor, s = necklace(tuple(indices[t] for t in word))
            if not s:
                break
            factors.append(factor)
            phase *= s
        else:
            result[PAIRS.index((i,j)),open_word,tuple(sorted(factors))] += phase
    return {k:v for k,v in result.items() if v}


def coordinates(polys, matrices, seeds=SEEDS):
    monomials = sorted({key for p in polys for key in p})
    open_words = sorted({w for _,w,_ in monomials})
    traces = sorted({w for _,_,factors in monomials for w in factors})
    lookup = {key:i for i,key in enumerate(monomials)}
    rows,cols,data = [],[],[]
    for i,p in enumerate(polys):
        for key,v in p.items():
            rows.append(i)
            cols.append(lookup[key])
            data.append(v)
    coeff = csr_matrix((data,(rows,cols)),shape=(len(polys),len(monomials)),dtype=np.int64)
    native = csr_matrix(matrices.reshape(52,676))
    parts = []
    for seed in seeds:
        first = assignment(seed, matrices) % P
        @cache
        def word(w):
            if not w:
                return np.eye(26,dtype=np.int64)
            if len(w) == 1:
                return first[w[0]]
            split = len(w)//2
            return word(w[:split]) @ word(w[split:]) % P
        values = np.stack([word(w).T.ravel() for w in open_words])
        opened = (native @ values.T).T % P
        open_index = {w:i for i,w in enumerate(open_words)}
        scalar = {w:int(np.trace(word(w))) % P for w in traces}
        word.cache_clear()
        part = np.zeros((len(polys),6,52),dtype=np.int64)
        for pair in range(6):
            ids, columns = [],[]
            for i,(q,w,factors) in enumerate(monomials):
                if q != pair:
                    continue
                factor = 1
                for t in factors:
                    factor = (factor*scalar[t]) % P
                ids.append(i)
                columns.append(factor*opened[open_index[w]] % P)
            if ids:
                part[:,pair] = coeff[:,ids] @ np.array(columns) % P
        parts.append(part.reshape(len(polys),312))
    return np.concatenate(parts,axis=1)


def run(per_case, out, points=3):
    matrices = generators()
    candidates = list(source_recipes(per_case))
    seeds = tuple(range(SEEDS[0], SEEDS[0]+points))
    retained = np.empty((0, len(seeds)*312), dtype=np.int64)
    ids = []
    for start in range(0,len(candidates),96):
        polys = [expansion(r) for r in candidates[start:start+96]]
        fresh = coordinates(polys, matrices, seeds)
        all_rows = np.vstack((retained, fresh))
        keep = independent(all_rows,P)
        ids.extend(start+j-len(retained) for j in keep if j>=len(retained))
        retained = all_rows[keep]
        if start%480 == 0:
            print(f"{start+len(fresh)}/{len(candidates)} rank {len(keep)}",flush=True)
    cols = independent(retained.T,P)
    determinant = int(nmod_mat(retained[:,cols].tolist(),P).det())
    result = {"shape":[4,3,3,1],"seeds":seeds,"prime":P,"per_case":per_case,
              "candidates":len(candidates),"rank":len(ids),"ids":ids,
              "recipes":[candidates[i] for i in ids],"cols":cols,"determinant":determinant,
              "rows":retained.tolist()}
    out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print({k:result[k] for k in ("rank","determinant","candidates")},flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--per-case",type=int,default=32)
    parser.add_argument("--points",type=int,default=3)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    run(args.per_case,args.out,args.points)
