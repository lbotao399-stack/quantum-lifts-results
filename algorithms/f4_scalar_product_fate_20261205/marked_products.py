"""Native eight-scalar cubic polynomials multiplied by the marked trace bilinear."""
import argparse
from itertools import combinations_with_replacement, permutations, product
import json
from pathlib import Path
import random

from flint import nmod_mat
import numpy as np

from cubic_boundaries import alt_column, corners
from marked_trace import HEIGHTS, PAIRS, SEEDS, P
from trace_boundaries import assignment, generators, independent, parity


def programs(width,count,seed,heights=HEIGHTS):
    rng = random.Random(seed)
    choices = [(i,j,k) for i,j in combinations_with_replacement(range(len(heights)),2)
               for k in range(len(heights)) if all((i,j,k).count(h)<=heights[h] for h in range(len(heights)))]
    rng.shuffle(choices)
    for n in range(count):
        slots = choices[n%len(choices)]
        untouched = [i for i in range(len(heights)) if i not in slots]
        marked = sorted(set(slots))
        rng.shuffle(untouched)
        rng.shuffle(marked)
        order = untouched+marked
        yield {"bilinear_columns":slots,"order":order,
               "axes":[[rng.randrange(width) for _ in range(heights[i]-slots.count(i))] for i in order]}


def assignments(slots,heights=HEIGHTS):
    order = [tuple(j for j,col in enumerate(slots) if col==i) for i in range(len(heights))]
    for filled in product(*(permutations(range(n),len(positions)) for n,positions in zip(heights,order))):
        labels = [None]*3
        remaining,sign = [],1
        for n,values,positions in zip(heights,filled,order):
            for pos,v in zip(positions,values):
                labels[pos] = v
            rest = tuple(i for i in range(n) if i not in values)
            remaining.append(rest)
            sign *= parity(values+rest)
        yield labels,remaining,sign


def values(prog, first, scalar_products, upper, lower, heights=HEIGHTS):
    slots,order,axes = prog["bilinear_columns"],prog["order"],prog["axes"]
    prefix = upper
    for i,arms in zip(order,axes):
        if i in slots:
            break
        prefix = alt_column(prefix,first,arms,P)
    table = np.zeros((2,len(lower),6,52),dtype=np.int64)
    for (i,j,k),labels,sign in assignments(slots,heights):
        value = prefix
        for col,arms in zip(order,axes):
            if col in slots and arms:
                value = alt_column(value,[first[t] for t in labels[col]],arms,P)
        scalar = (lower @ value.ravel()).astype(np.int64) % P
        def add(which,u,v,last,factor):
            if u==v:
                return
            pair=PAIRS.index(tuple(sorted((u,v))))
            table[which,:,pair] += (factor if u<v else -factor)*scalar[:,None]*scalar_products[last]
        add(0,i,j,k,sign)
        add(0,j,k,i,-sign)
        add(1,i,j,k,sign)
    return table.reshape(2*len(lower),312) % P


def run(trace,extensions,width,count,seed,out):
    source_rows=trace["rows"][:]
    for e in extensions:
        if len(source_rows)!=e["previous_rank"]:
            raise ValueError("Wrong previous marked frame")
        source_rows.extend(e["rows"])
    rows=np.array(source_rows)
    base=len(rows)
    lo,up,_=corners(width,P)
    joins=[(0,1,2)] if width==3 else [(0,1,2,3),(0,2,1,3),(0,2,3,1)]
    lower=np.stack([lo.transpose(join).ravel() for join in joins])
    native=generators()
    first=[(assignment(s,native)%P).astype(np.float64) for s in SEEDS]
    gram=[np.einsum("mij,kji->km",native,x).astype(np.int64)%P for x in first]
    selected=[]
    for n,prog in enumerate(programs(width,count,seed)):
        new=np.concatenate([values(prog,x,g,up,lower) for x,g in zip(first,gram)],axis=1)
        all_rows=np.vstack((rows,new))
        keep=independent(all_rows,P)
        for i in keep[len(rows):]:
            mode,j=divmod(i-len(rows),len(joins))
            selected.append({"program_id":n,**prog,"lower_axes":joins[j],
                             "bilinear":"closed_difference" if mode==0 else "single"})
        rows=all_rows[keep]
        if n%10==9 or len(rows)==315:
            print(f"{n+1}/{count} programs, rank {len(rows)}",flush=True)
        if len(rows)>=315:
            if len(rows)>315:
                raise ArithmeticError("Character bound exceeded")
            break
    cols=independent(rows.T,P)
    det=int(nmod_mat(rows[:,cols].tolist(),P).det())
    result={"kind":"bilinear_product","width":width,"seeds":SEEDS,"prime":P,
            "count":count,"recipe_seed":seed,"previous_rank":base,"rank":len(rows),
            "recipes":selected,"rows":rows[base:].tolist(),"cols":cols,"determinant":det}
    out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print({k:result[k] for k in ("width","previous_rank","rank","determinant")})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace",type=Path,required=True)
    parser.add_argument("--append",type=Path,action="append",default=[])
    parser.add_argument("--width",type=int,choices=(3,4),required=True)
    parser.add_argument("--count",type=int,default=60)
    parser.add_argument("--seed",type=int,default=20261205318)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    run(json.loads(args.trace.read_bytes()),[json.loads(p.read_bytes()) for p in args.append],
        args.width,args.count,args.seed,args.out)
