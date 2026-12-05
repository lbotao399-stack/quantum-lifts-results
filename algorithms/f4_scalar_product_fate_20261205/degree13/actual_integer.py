"""Reconstruct all three actual substituted scalars over the integers."""
import argparse
from collections import Counter
from functools import cache
import gzip
from itertools import combinations, permutations, product
import json
from pathlib import Path
import random
import sys

import numpy as np
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from verify_action import components


def magnitude(x):
    return max(int(x.max()),-int(x.min()))


def triples(tensor, matrices):
    # Reverse all three tensor arms in the alternating column. Acting on distinct
    # arms commutes, and reversing the three label positions has sign minus one.
    previous = {():tensor}
    norms = [int(abs(m).sum(axis=1).max()) for m in matrices]
    for pos,arm in enumerate((2,1,0)):
        current = {}
        for subset in combinations(range(4),pos+1):
            value = np.zeros_like(tensor)
            bound = 0
            for j,label in enumerate(subset):
                parent = previous[subset[:j]+subset[j+1:]]
                front = np.moveaxis(parent,arm,0)
                bound += norms[label]*magnitude(parent)
                if bound >= 2**62:
                    raise OverflowError("Alternating native tensor exceeds its integer bound")
                acted = (matrices[label]@front.reshape(26,-1)).reshape(front.shape)
                value += (-1)**(pos-j)*np.moveaxis(acted,0,arm)
            current[subset] = value
        previous = current
    return [(-1)**(i+1)*previous[tuple(j for j in range(4) if j!=i)] for i in range(4)]


def pairing(a,b):
    x,y = a.ravel(),b.ravel()
    bound = magnitude(x)*magnitude(y)
    if not bound:
        return 0
    if bound >= 2**62:
        return sum(int(u)*int(v) for u,v in zip(x,y))
    block = max(1,((1<<62)-1)//bound)
    return sum(int(x[i:i+block]@y[i:i+block]) for i in range(0,len(x),block))


def actual(first, corners, sectors):
    low,up,_ = corners[4]
    fields = [csr_matrix(x) for x in first]
    left = triples(low,[m.T.tocsr() for m in fields])
    right = triples(up.transpose(0,2,1,3),fields)
    entries = {}
    for k,r in enumerate(right):
        for j,m in enumerate(triples(r,fields)):
            for i,l in enumerate(left):
                entries[i,j,k] = pairing(l,m)

    @cache
    def symmetric(t):
        return sum(entries[v] for v in permutations(t))

    gram = np.einsum("nij,mji->nm",first,first).tolist()
    direct = [sum(c*symmetric(tuple(t))*gram[g[0]][g[1]]*gram[h[0]][h[1]]
                  for c,t,(g,h) in sector["terms"]) for sector in sectors]
    top = 2*sum(symmetric((i,j,k))*gram[i][j]*gram[k][0] for i,j,k in product(range(4),repeat=3))
    if top!=direct[next(i for i,s in enumerate(sectors) if s["shape"]==[4,3,3,3])]:
        raise ArithmeticError("Direct metric contraction of the actual highest scalar failed")
    return direct


def run(frame, checkpoint, out):
    packet=json.loads(gzip.decompress(frame.read_bytes()))
    sectors=json.loads((HERE.parent/"substitution.json").read_bytes())["highest_sectors"]
    if [s["shape"] for s in sectors]!=packet["actual_shapes"]:
        raise ArithmeticError("Mismatched scalar constituents")
    # Verify the 34 coefficients directly in the original formal factors.
    terms=Counter()
    for i,j,k in product(range(4),repeat=3):
        grams=tuple(sorted((tuple(sorted((i,j))),tuple(sorted((k,0))))))
        terms[tuple(sorted((i,j,k))),grams]+=2
    s=next(s for s in sectors if s["shape"]==[4,3,3,3])
    if dict(terms)!={(tuple(t),tuple(map(tuple,g))):c for c,t,g in s["terms"]}:
        raise ArithmeticError("The published scalar combination failed the coefficient test")
    native,bases = components()
    seeds=packet["point_seeds"]
    from hashlib import sha256
    pin=sha256(frame.read_bytes()).hexdigest()
    saved=json.loads(checkpoint.read_bytes()) if checkpoint.exists() else {"frame_sha256":pin,"columns":[]}
    if saved["frame_sha256"]!=pin:
        raise ValueError("Actual-scalar checkpoint belongs to another frame")
    for seed in seeds[len(saved["columns"]):]:
        rng=random.Random(seed)
        first=np.stack([sum(rng.randrange(-3,4)*m for m in native) for _ in range(4)])
        column=actual(first,bases,sectors)
        j=len(saved["columns"])
        if [v%1009 for v in column]!=[r[j] for r in packet["actual_rows"]]:
            raise ArithmeticError(("Native integer scalar disagrees with the published row",seed))
        saved["columns"].append(column)
        tmp=checkpoint.with_suffix(".tmp")
        tmp.write_text(json.dumps(saved,separators=(",",":")))
        tmp.replace(checkpoint)
        if (j+1)%10==0:
            print(f"{j+1}/{len(seeds)} exact scalar points",flush=True)
    data={"point_seeds":seeds,"shapes":[s["shape"] for s in sectors],"rows":list(zip(*saved["columns"]))}
    out.write_bytes(gzip.compress(json.dumps(data,separators=(",",":")).encode(),mtime=0))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frame",type=Path,default=HERE/"scalar-frame.json.gz")
    parser.add_argument("--checkpoint",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    run(args.frame,args.checkpoint,args.out)
