"""Scan a registered pure-dotted charge window by finite and stable conjugation characters."""
import argparse
from collections import Counter
from functools import cache
import json
from math import factorial, prod
from pathlib import Path

from cochain_dimensions import colour_traces
from degree_ten_census import digest, read
from review_cochain_dimensions import colour, permutations_by_type, subtypes


@cache
def series(cycles,total):
    if not cycles:
        return int(total==0)
    k,*rest=cycles
    return sum(series(tuple(rest),total-i) for i in range(0,total+1,k))


@cache
def positive_letters(cycles, a, b):
    if not cycles:
        return int(a==b==0)
    k,*rest=cycles
    return sum(positive_letters(tuple(rest),a-i,b-j) for i in range(0,a+1,k)
               for j in range(0,b+1,k) if i or j)


def scan(repository, registration):
    plan=read(registration)
    n=plan["colours"]
    first,last=plan["total_dotted_degree"]
    if n<3 or not 1<=first<=last or plan["theta_degrees"]!=[0,0,0]:
        raise ValueError("Invalid registered charge window")
    trace=colour_traces(repository)
    weights=[(q-b,b) for q in range(first,last+1) for b in range(q//2,-1,-1)]
    charges={w:[] for w in weights}
    for y in range(last+1):
        total=Counter()
        for cycles,size in permutations_by_type(y).items():
            if size!=factorial(y)//prod(k**m*factorial(m) for k,m in Counter(cycles).items()):
                raise ArithmeticError("Cycle counts differ")
            finite=trace(n,cycles)
            stable=trace(max(1,y),cycles)
            for rows,g in ((finite,n),(stable,0)):
                ordinary,transpose=colour(g,cycles)
                if (ordinary,(-1)**y*transpose)!=rows:
                    raise ArithmeticError("The two colour characters differ")
            # Each cycle consists of odd letters and contributes its permutation sign.
            sign=(-1)**(y-len(cycles))
            subsets=subtypes(cycles)
            for a,b in weights:
                if y>a+b:
                    continue
                value=positive_letters(cycles,a,b)
                separate=sum(m*(-1)**(len(cycles)-len(s))*series(s,a)*series(s,b) for s,m in subsets.items())
                if value!=separate:
                    raise ArithmeticError("The two signed letter characters differ")
                for g,(u,v) in (("finite",finite),("stable",stable)):
                    for parity in (-1,1):
                        total[a,b,g,parity]+=sign*value*size*(u+parity*v)
        for w,rows in charges.items():
            if y>sum(w):
                continue
            row=[]
            for g in ("finite","stable"):
                for c in (-1,1):
                    dimension,remainder=divmod(total[w[0],w[1],g,c],2*factorial(y))
                    if remainder or dimension<0:
                        raise ArithmeticError("The conjugation character is nonintegral")
                    row.append(dimension)
            if any(row[i]>row[i+2] for i in (0,1)):
                raise ArithmeticError("The finite dimension exceeds the stable trace dimension")
            rows.append(row)
    selected=None
    records=[]
    for (a,b),rows in charges.items():
        indices=[sum((-1)**y*r[k] for y,r in enumerate(rows)) for k in range(4)]
        if selected is None and indices[0]!=indices[2]:
            selected=[a,b]
        records.append(dict(dotted=[a,b],length_dimensions=rows,euler_characteristics=indices))
    return dict(registration_sha256=digest(registration),colours=n,
                column_order=["finite_negative","finite_positive","stable_negative","stable_positive"],
                dominant_charges=len(records),ordinary_charges=sum(1 if a==b else 2 for a,b in weights),
                selected=selected,charges=records)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--registration",type=Path,required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args=p.parse_args()
    result=scan(args.repository.resolve(),args.registration)
    raw=(json.dumps(result,separators=(",",":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes()!=raw:
        raise ArithmeticError("The registered index scan differs")
    print(result["ordinary_charges"],result["dominant_charges"],result["selected"])
