"""Check the balanced G2 scalar minor, explicit primitives and full character dimension."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np

from modular_minors import determinant
from scalar_boundaries import primitive


def multiply(a,b):
    result = Counter()
    for (i,j),x in a.items():
        for (k,l),y in b.items():
            result[i+k,j+l] += x*y
    return result


def scalar_dimension(weight):
    short = [(1,0),(0,1),(1,1)]
    long = [(1,-1),(2,1),(1,2)]
    positive = short+long
    roots = positive+[(-i,-j) for i,j in positive]+[(0,0),(0,0)]
    symmetric = [Counter({(0,0):1})]+[Counter() for _ in range(max(weight))]
    for x,y in roots:
        for n in range(1,len(symmetric)):
            for (i,j),v in symmetric[n-1].items():
                symmetric[n][i+x,j+y] += v
    denominator = {(0,0):1}
    for root in positive:
        denominator = multiply(denominator,{(0,0):1,root:-1})
    total = multiply(multiply(symmetric[weight[0]],symmetric[weight[1]]),symmetric[weight[2]])
    return sum(v*total[-i,-j] for (i,j),v in denominator.items())


def seven_matrices(points,seed,prime):
    # The Lie algebra is the kernel of contraction of a two-form with the
    # invariant three-form. Each of its seven equations uses three disjoint pairs.
    triples = [(0,1,2,1),(0,3,4,1),(0,5,6,1),(1,3,5,1),(1,4,6,-1),(2,3,6,-1),(2,4,5,-1)]
    pairs = list(combinations(range(7),2))
    equations = [{} for _ in range(7)]
    for i,j,k,sign in triples:
        equations[k][(i,j)] = sign
        equations[j][(i,k)] = -sign
        equations[i][(j,k)] = sign
    pivots = [min(e) for e in equations]
    free = [pair for pair in pairs if pair not in pivots]
    if len(free)!=14 or set.union(*(set(e) for e in equations))!=set(pairs):
        raise ArithmeticError("Invalid seven-dimensional colour realization")
    rng = np.random.Generator(np.random.PCG64(seed))
    coordinates = rng.integers(prime,size=(points,3,14),dtype=np.int64)
    x = np.zeros((points,3,7,7),dtype=np.int64)
    for p,(i,j) in enumerate(free):
        x[:,:,i,j] = coordinates[:,:,p]
    for e,pivot in zip(equations,pivots):
        left,right = pivot
        x[:,:,left,right] = -e[pivot]*sum(s*x[:,:,i,j] for (i,j),s in e.items() if (i,j)!=pivot)
    return (x-np.swapaxes(x,2,3))%prime


def check_primitives(words,weight):
    from fortuity.bmn.words import Q_expr
    from invariants import canon
    terms = 0
    for w in words:
        if tuple(sum(tr.count(i) for tr in w) for i in range(3))!=tuple(weight):
            raise ArithmeticError("Wrong scalar weight")
        source = primitive(w)
        variation = Counter()
        for traces,c in Q_expr(source).items():
            sign,inv = canon((),traces)
            if sign:
                variation[inv] += sign*c
        sign,target=canon((),w)
        variation[target] -= 2*sign
        if any(variation.values()):
            raise ArithmeticError("The explicit one-fermion source does not give twice its scalar target")
        terms += len(source)
    return terms


def review(repository,libraries,packet):
    drivers=repository/"algorithms/bmn_rank_certificates_20261117/runtime/work/sp3-native.nosync"
    sys.path.insert(0,str(drivers))
    import g2_bmn_native_v1 as native
    native.HERE = libraries
    prime=packet["prime"]
    if (packet["group"]!="G2" or packet["spin"]!=0 or prime!=251
            or sum(packet["weight"])%2!=1 or not all(v>0 for v in packet["weight"])):
        raise ValueError("Unsupported odd scalar sector")
    words = [tuple(tuple(t) for t in w) for w in packet["witnesses"]]
    if len(set(words))!=len(words):
        raise ValueError("Repeated scalar witness")
    terms = check_primitives(words,packet["weight"])
    print("native Q0",terms,flush=True)
    letters = seven_matrices(packet["points"],packet["seed"],prime)
    evaluated = np.empty((len(words),len(letters)),dtype="<u2")
    for start in range(0,len(letters),64):
        part = letters[start:start+64]
        n=len(part)
        fields = {i:(0,np.ascontiguousarray(part[:,i:i+1])) for i in range(3)}
        fields.update({i:(1,np.empty((n,0,7,7),dtype=np.int64)) for i in (3,4,5)})
        fields[6]=(0,np.zeros((n,1,7,7),dtype=np.int64))
        frame=SimpleNamespace(group="G2",degrees=[0],k=0,p=prime,P=n,ncols=n,L=fields)
        evaluated[:,start:start+n] = native.word_values(words,frame,False)
    if sha256(evaluated.tobytes()).hexdigest()!=packet["evaluation_sha256"]:
        raise ArithmeticError("The independent seven-dimensional trace rectangle differs")
    columns = packet["evaluation_columns"]
    if len(set(columns))!=len(words) or len(columns)!=len(words):
        raise ValueError("The claimed minor is not square")
    det=determinant(evaluated[:,columns],prime)
    dimension = scalar_dimension(packet["weight"])
    if not det or det!=packet["determinant"] or len(words)!=packet["rank_lower"] or len(words)>dimension:
        raise ArithmeticError("The determinant or its character bound differs")
    return dict(group="G2",weight=packet["weight"],points=len(letters),checked_scalar_entries=evaluated.size,
                rational_dimension=dimension,verified_boundary_rank_lower=len(words),determinant=det,
                primitive_terms=terms,cohomology_upper=dimension-len(words))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("repository","libraries","packet","out"):
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    result=review(a.repository.resolve(),a.libraries.resolve(),json.loads(a.packet.read_bytes()))
    a.out.write_text(json.dumps(result,indent=2)+"\n")
    print(result,flush=True)
