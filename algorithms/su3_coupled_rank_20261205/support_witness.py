"""Evaluate the two nonzero first-order source profiles on exact integral colour assignments."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import factorial, lcm
from pathlib import Path
import sys

import numpy as np

from action import PRIME


def species(letter):
    return len(letter[2]), letter[0] + letter[1]


@lru_cache(None)
def wedge(k, left, right):
    def masks(degree):
        return [sum(1 << i for i in subset) for subset in combinations(range(k), degree)]
    first, second = masks(left), masks(right)
    grouped = {mask:[] for mask in masks(left+right)}
    for i, a in enumerate(first):
        for j, b in enumerate(second):
            if a & b:
                continue
            inversions = sum((a >> (t+1)).bit_count() for t in range(k) if b & (1 << t))
            grouped[a|b].append((i, j, (-1)**inversions))
    starts, pairs = [], []
    for group in grouped.values():
        starts.append(len(pairs))
        pairs.extend(group)
    i,j,sign = np.asarray(pairs,dtype=np.int64).T
    return i,j,sign,starts


def integer_evaluate(words, coefficients, fields, k):
    largest = max(int(np.max(np.abs(m))) for _,m in fields)
    length = max(sum(map(len, word)) for word in words)
    matrix_size = fields[0][1].shape[-1]
    if any(m.shape[-2:] != (matrix_size,matrix_size) for _,m in fields):
        raise ValueError("Colour matrices must use one common size")
    # Each ordered product of traces has at most matrix_size**length colour assignments
    # and at most k! assignments of distinct exterior generators.
    if (matrix_size*largest)**length * factorial(k) >= 2**62:
        raise OverflowError("The integer exterior evaluation requires a wider accumulator")

    def multiply(a, b, matrix):
        left,x = a
        right,y = b
        func = np.matmul if matrix else np.multiply
        if not left or not right:
            return left + right, func(x,y)
        i,j,sign,starts = wedge(k,left,right)
        product = func(x[i],y[j]) * (sign[:,None,None] if matrix else sign)
        return left+right, np.add.reduceat(product, starts, axis=0)

    @lru_cache(4096)
    def prefix(trace):
        if len(trace) == 1:
            return fields[trace[0]]
        return multiply(prefix(trace[:-1]), fields[trace[-1]], True)

    @lru_cache(None)
    def trace_value(trace):
        degree, value = prefix(trace)
        return degree, np.trace(value,axis1=-2,axis2=-1)

    @lru_cache(4096)
    def multitrace(word):
        if len(word)==1:
            return trace_value(word[0])
        return multiply(multitrace(word[:-1]), trace_value(word[-1]), False)

    den = lcm(*(c.denominator for c in coefficients))
    value = sum(int(c*den) * int(multitrace(word)[1].item()) for word,c in zip(words,coefficients,strict=True))
    return Fraction(value, den)


def read_source(package):
    path=package/"quantum_source/Q1.json.gz"
    raw=path.read_bytes()
    manifest=json.loads((path.parent/"result.json").read_bytes())
    if sha256(raw).hexdigest()!=manifest["files"][path.name]:
        raise ValueError("Original first quantum image changed")
    terms=json.loads(gzip.decompress(raw))["terms"]
    return [(Fraction(c), tuple(tuple((i,j,tuple(f)) for i,j,f in trace) for trace in w)) for c,w in terms]


def check(package):
    runtime=package/"runtime/work/sp3-native.nosync"
    sys.path.insert(0,str(runtime))
    import sp_environment
    from fortuity.full.evalg import Frame, is_ferm
    from native_su_values_v1 import word_values
    plan=json.loads((runtime/"su3_correction_profiles_v1.json").read_bytes())
    source=read_source(package)
    results=[]
    for t,diagonal in ((9,{(1,0),(1,1)}),(12,{(0,1),(1,0)})):
        target=plan["targets"][t]
        expected=Counter({tuple(k):n for k,n in target["profile"]})
        terms=[(c,w) for c,w in source if Counter(species(l) for tr in w for l in tr)==expected]
        coeffs=[v for v,_ in terms]
        words=[w for _,w in terms]
        letters=sorted({l for w in words for tr in w for l in tr})
        ids={letter:i for i,letter in enumerate(letters)}
        encoded=[tuple(tuple(ids[l] for l in tr) for tr in w) for w in words]
        k=target["fermions"]
        rng=np.random.default_rng(73)
        frame=Frame(3,1,k,[k],letters,seed=73,p=PRIME)
        fields=[]
        for letter in letters:
            odd=int(is_ferm(letter))
            field=rng.integers(-3,4,size=(k if odd else 1,3,3),dtype=np.int64)
            if species(letter) in diagonal:
                field *= np.eye(3,dtype=np.int64)
            field[:,2,2]=-field[:,0,0]-field[:,1,1]
            fields.append((odd,field))
            frame.L[letter][1][0]=field % PRIME
        value=integer_evaluate(encoded,coeffs,fields,k)
        reduced=value.numerator * pow(value.denominator,-1,PRIME) % PRIME
        total=0
        for start in range(0,len(words),512):
            vals=word_values(words[start:start+512],frame)[:,0]
            row=[c.numerator * pow(c.denominator,-1,PRIME) % PRIME for c in coeffs[start:start+512]]
            total=(total+int(np.asarray(row,dtype=np.int64)@vals))%PRIME
        if not value or reduced!=total:
            raise ArithmeticError("Integer trace evaluation and original exterior engine differ")
        surviving=[]
        for s in plan["sources"]:
            if t not in s["targets"]:
                continue
            before=Counter({tuple(key):n for key,n in s["profile"]})
            parents=list((before-expected).elements())
            pair=list((expected-before).elements())
            if len(parents)!=1 or len(pair)!=2:
                raise ArithmeticError("A structural coupling does not split one native letter")
            if not set(pair)<=diagonal:
                surviving.append(s["index"])
        results.append({"target":t,"full_source_terms":len(words),"diagonal_species":sorted(map(list,diagonal)),
                        "top_exterior_coefficient":str(value),"residue_mod_1000033":total,
                        "possible_first_source_profiles":surviving})
    if sum(x["full_source_terms"] for x in results)!=len(source):
        raise ArithmeticError("A nonzero profile of the first quantum image was omitted")
    if set(results[0]["possible_first_source_profiles"]) & set(results[1]["possible_first_source_profiles"]):
        raise ArithmeticError("The two necessary supports are not disjoint")
    return results


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--package",type=Path,required=True)
    p.add_argument("--write",type=Path)
    a=p.parse_args()
    report=check(a.package.resolve())
    out=json.dumps(report,indent=2)+"\n"
    if a.write:
        a.write.write_text(out)
    print(out,end="")
