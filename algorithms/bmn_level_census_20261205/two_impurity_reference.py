"""Fresh reference calculation for the registered two-flavour production windows."""
import argparse
from collections import Counter
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from cartan_products import run as product_table
from characters import generate, positive_roots
from review import check_image, proper_products
from two_flavours import compute
from two_impurity_timing import StageTimes


def direct_counts(group, levels):
    """Conventional Weyl constant terms, restricted to the needed marked fields."""
    roots=positive_roots(group)
    rank=len(roots[0])
    zero=(0,)*rank
    adjoint=[zero]*rank+roots+[tuple(-x for x in w) for w in roots]
    last=max(levels)//2
    sym=[np.zeros((4*k+1,)*rank,dtype=np.int64) for k in range(last+1)]
    sym[0].fill(1)
    for w in adjoint:
        for k in range(1,last+1):
            size=sym[k-1].shape[0]
            sym[k][tuple(slice(2+x,2+x+size) for x in w)]+=sym[k-1]
    denominator={zero:1}
    for w in roots:
        new=Counter(denominator)
        for k,n in denominator.items(): new[tuple(i+j for i,j in zip(k,w))]-=n
        denominator={k:n for k,n in new.items() if n}
    counts={}
    for b in range(3):
        for s in range(b+1):
            marks=Counter()
            for bosons in combinations_with_replacement(range(len(adjoint)),b-s):
                for fermions in combinations(range(len(adjoint)),s):
                    w=tuple(sum(adjoint[i][j] for i in bosons+fermions) for j in range(rank))
                    marks[w]+=1
            shifts=Counter()
            for v,n in marks.items():
                for w,m in denominator.items(): shifts[tuple(i+j for i,j in zip(v,w))]+=n*m
            for level in levels:
                k=level//2-b-s
                counts[level,b,s]=sum(n*int(sym[k][tuple(2*k-j for j in w)]) for w,n in shifts.items()
                                      if n and all(abs(j)<=2*k for j in w))
    return counts


def calculate(repository,libraries,group,levels,method,stages):
    rows=[]
    certificates=[]
    with stages.measure("characters"):
        counts=direct_counts(group,levels) if method=="direct" else {}
    for level in levels:
        if method=="published":
            with stages.measure("characters"):
                characters=generate(group,level)
                for b in range(3):
                    for s in range(b+1):
                        counts[level,b,s]=sum(c["blocks"][s]["dimension"] for c in characters["columns"]
                                              if c["weight"][2]==0 and c["weight"][1]<=b)
        with stages.measure("products_and_checks"):
            cartan=product_table(group,level,max_b=2)
            checked_products=proper_products(cartan)
        previous=[]
        images=[]
        for b in range(3):
            dims=[counts[level,b,s] for s in range(b+1)]
            products=[checked_products.get((b,s),0) for s in range(b+1)]
            outgoing=[0]
            for s in range(1,b+1):
                needed=dims[s-1]-products[s-1]-outgoing[s-1]
                if needed:
                    with stages.measure("boundaries_and_checks"):
                        packet=compute(repository,libraries,group,level,b,s,needed)
                        actual,_=check_image(packet,repository,libraries,group,level,b,s,compiled=True)
                    if actual!=needed: raise ArithmeticError("The native image is incomplete")
                    images.append(dict(b=b,image=packet))
                outgoing.append(needed)
            h=[d-r-i for d,r,i in zip(dims,outgoing,outgoing[1:]+[0])]
            if h!=products: raise ArithmeticError("Products and the two boundary minors do not saturate")
            highest=[v-(previous[s] if s<len(previous) else 0) for s,v in enumerate(h)]
            rows.append(dict(level=level,b=b,cochains=dims,outgoing=outgoing,cohomology=h,
                             proper=products,fortuitous=[0]*len(h),highest=highest))
            previous=h
        certificates.append(dict(level=level,images=images,products=cartan))
    return dict(group=group,rows=rows),dict(certificates=certificates)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("repository","libraries","out"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--group",choices=("G2","Sp3"),required=True)
    p.add_argument("--characters",choices=("direct","published"),default="direct")
    a=p.parse_args()
    stages=StageTimes()
    answer,checks=calculate(a.repository.resolve(),a.libraries.resolve(),a.group,(18,22,26,30),a.characters,stages)
    with stages.measure("serialization"):
        a.out.mkdir(parents=True,exist_ok=False)
        for name,data in (("answer",answer),("certificate",checks)):
            (a.out/(name+".json")).write_text(json.dumps(data,separators=(",",":"))+"\n")
    stages.save(a.out)
