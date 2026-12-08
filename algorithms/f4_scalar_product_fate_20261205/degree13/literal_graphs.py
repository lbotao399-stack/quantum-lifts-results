"""Independently contract the native cubic-source coefficients and their rational images."""
import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import permutations, product
import gzip
from hashlib import sha256
import json
from math import factorial, prod
from pathlib import Path
import random
import sys

import numpy as np
from scipy.sparse import csr_matrix

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from verify_action import apply_column, components, mag, prepare_graphs
from verify_native import sign

P=1009
PAIRS=[(i,j) for i in range(4) for j in range(i+1,4)]


@cache
def flags_with_holes(heights, slots):
    grouped=Counter()
    for flags in product(*(permutations(range(h)) for h in heights)):
        rest=list(flags)
        chosen=[]
        for col in slots:
            chosen.append(rest[col][0])
            rest[col]=rest[col][1:]
        phase=prod(sign(v) for v in flags)*prod(sign(v) for v in rest)
        key=tuple(chosen),tuple(tuple(sorted(v)) for v in rest),phase
        grouped[key]+=1
    if any(n!=prod(factorial(len(rest)) for rest in remaining)
           for (_,remaining,_),n in grouped.items()):
        raise ArithmeticError("Explicit epsilon-permutation multiplicities disagree")
    return list(grouped)


def graph_sample(recipes,bases,x,native,need_open,heights):
    mats=[csr_matrix(m) for m in x]
    norms=[int(abs(m).sum(axis=1).max()) for m in mats]
    bracket=[x[i]@x[j]-x[j]@x[i] for i,j in PAIRS]
    actions=[0]*len(recipes)
    opened=np.zeros((len(recipes),6,52),dtype=np.int64) if need_open else None
    for (width,marks,order,axes),choices in prepare_graphs(recipes,bases).items():
        prefix=bases[width][1]
        for c,arms in zip(order,axes):
            if c not in marks:
                prefix=apply_column(prefix,mats,norms,arms,tuple(range(heights[c])))
        for (u,v),remaining,phase in flags_with_holes(heights,marks):
            if u==v or (marks[0]==marks[1] and u>v):
                continue
            pair=PAIRS.index((min(u,v),max(u,v)))
            phase*=1 if u<v else -1
            upper=prefix
            for c,arms in zip(order,axes):
                if c in marks:
                    upper=apply_column(upper,mats,norms,arms,remaining[c])
            front={}
            for i,arm,lower,lower_norm in choices:
                if arm not in front:
                    a=np.moveaxis(upper,arm,0).reshape(26,-1)
                    front[arm]=(a,mag(a))
                a,bound=front[arm]
                if bound*lower_norm>=2**62:
                    raise OverflowError("Open colour contraction exceeds int64")
                dual=lower@a.T
                b=bracket[pair]
                if 676*mag(dual)*mag(b)<2**62:
                    val=int(np.sum(dual*b))
                else:
                    val=sum(int(t)*int(s) for t,s in zip(dual.ravel(),b.ravel()))
                actions[i]+=phase*val
                if need_open:
                    opened[i,pair]+=phase*(native@(dual.ravel()%P))
    return actions,None if opened is None else opened%P


def closed_sample(recipe,bases,x,native,need_open):
    if recipe["bilinear"]!="closed_difference":
        raise ValueError("Unknown bilinear source")
    # Both terms in the differential are the same alternating three-colour trace.
    if not need_open:
        return [0],None
    mats=[csr_matrix(m) for m in x]
    norms=[int(abs(m).sum(axis=1).max()) for m in mats]
    width=recipe["width"]
    low,up,_=bases[width]
    low=low.transpose(recipe["lower_axes"]).ravel()
    metric=np.stack([native@(m.T.ravel()%P) for m in x])
    answer=np.zeros((1,6,52),dtype=np.int64)
    slots=tuple(recipe["bilinear_columns"])
    heights=(4,4,4,1)
    for (i,j,k),remaining,phase in flags_with_holes(heights,slots):
        tensor=up
        for c,arms in zip(recipe["order"],recipe["axes"]):
            tensor=apply_column(tensor,mats,norms,arms,remaining[c])
        f=int((low%P)@(tensor.ravel()%P))%P
        for u,v,t,sgn in ((i,j,k,phase),(j,k,i,-phase)):
            if u!=v:
                pair=PAIRS.index((min(u,v),max(u,v)))
                answer[0,pair]+=f*sgn*(1 if u<v else -1)*metric[t]
    return [0],answer%P


def sample(kind, recipes, bases, x, native, need_open):
    if kind=="closed":
        return closed_sample(recipes[0],bases,x,native,need_open)
    if kind!="gram":
        return graph_sample(recipes,bases,x,native,need_open,(4,4,4,1))
    action=[0]*len(recipes)
    opened=np.zeros((len(recipes),6,52),dtype=np.int64) if need_open else None
    for k in range(4):
        perm=list(range(4))
        perm[k],perm[3]=perm[3],perm[k]
        derivative,source=graph_sample(recipes,bases,x[perm],native,need_open,(4,4,3))
        factor=int(np.sum(x[k]*x[0].T))*(1 if k==3 else -1)
        action=[s+factor*v for s,v in zip(action,derivative)]
        if need_open:
            for j,(u,v) in enumerate(PAIRS):
                a,b=perm[u],perm[v]
                p=PAIRS.index((min(a,b),max(a,b)))
                opened[:,p]+=(1 if a<b else -1)*(factor%P)*source[:,j]
    return action,None if opened is None else opened%P


def run(folder,kind,start,stop,points,checkpoint,out):
    raw=(folder/"source-basis.json.gz").read_bytes()
    basis=json.loads(gzip.decompress(raw))
    def category(r):
        if "bilinear" in r:
            return "closed"
        if "gram_dressing" in r:
            return "gram"
        return str(r["width"])
    ids=[i for i,r in enumerate(basis["recipes"]) if category(r)==kind][start:stop]
    if not ids:
        raise ValueError("Empty native graph range")
    recipes=[basis["recipes"][i] for i in ids]
    if kind=="closed" and len(recipes)!=1:
        raise ValueError("The published source contains one closed product")
    native,bases=components()
    sparse=csr_matrix(native.reshape(52,676))
    den=bases[recipes[0]["width"]][2]
    original=gzip.decompress((folder/"source-minor.u16.gz").read_bytes())
    if sha256(original).hexdigest()!=basis["source_minor_sha256"]:
        raise ValueError("Stored native minor changed")
    minor=np.frombuffer(original,dtype="<u2").reshape(999,999)
    cols=np.array(basis["columns"])
    seeds=list(range(20261205000,20261205000+points))
    seed_pos={s:i for i,s in enumerate(basis["point_seeds"])}
    signature={"basis_sha256":sha256(raw).hexdigest(),"ids":ids,"point_seeds":seeds,"denominator":den}
    saved=json.loads(checkpoint.read_bytes()) if checkpoint.exists() else {**signature,"columns":[],"minor_entries":0}
    if {k:saved[k] for k in signature}!=signature:
        raise ValueError("The independent replay checkpoint has different inputs")
    for seed in seeds[len(saved["columns"]):]:
        rng=random.Random(seed)
        x=np.stack([sum(rng.randrange(-3,4)*m for m in native) for _ in range(4)])
        val,opened=sample(kind,recipes,bases,x,sparse,seed in seed_pos)
        if opened is not None:
            which=np.flatnonzero(cols//312==seed_pos[seed])
            source=opened.reshape(len(ids),312)*pow(den,-1,P)%P
            if not np.array_equal(source[:,cols[which]%312],minor[np.ix_(ids,which)]):
                raise ArithmeticError(("Cubic source minor failed",seed,ids))
            saved["minor_entries"]+=len(ids)*len(which)
        saved["columns"].append(val)
        tmp=checkpoint.with_suffix(".tmp")
        tmp.write_text(json.dumps(saved,separators=(",",":")))
        tmp.replace(checkpoint)
        if len(saved["columns"])%10==0:
            print(f'{kind} {ids[0]}: {len(saved["columns"])}/{points} exact points',flush=True)
    result={**signature,"minor_entries":saved["minor_entries"],"rows":list(zip(*saved["columns"]))}
    out.write_bytes(gzip.compress(json.dumps(result,separators=(",",":")).encode(),mtime=0))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=HERE/"data")
    parser.add_argument("--kind",choices=("3","4","closed","gram"),required=True)
    parser.add_argument("--start",type=int,default=0)
    parser.add_argument("--stop",type=int)
    parser.add_argument("--points",type=int,default=180)
    parser.add_argument("--checkpoint",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    run(args.data,args.kind,args.start,args.stop,args.points,args.checkpoint,args.out)
