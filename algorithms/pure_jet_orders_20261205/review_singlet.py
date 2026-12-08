"""Test the expanded fifth-order source directly under flavour and colour transformations."""
import argparse
from collections import defaultdict
from fractions import Fraction
import json
from math import prod
from pathlib import Path

from review_lift import frame,read_terms


def check(chart,diagonals):
    from su_trace_adapter_v1 import canonical_multi,conjugate_word
    scalar=diagonals["colour_scalar_diagonals"]
    odd=diagonals["colour_fermion_diagonals"]
    generators=((0,1),(1,0),(1,2),(2,1))
    variations={g:defaultdict(Fraction) for g in generators}
    conjugation=defaultdict(Fraction)
    coefficient=Fraction()
    total=0
    for word,n in read_terms(chart):
        if sum(len(theta)==2 for tr in word for a,b,theta in tr)!=1:
            raise ArithmeticError("Expected precisely one matter fermion")
        value=1
        for tr in word:
            factors=[]
            for a,b,theta in tr:
                if a+b:
                    raise ArithmeticError("Unexpected dotted degree in the leading term")
                if len(theta)==1:
                    factors.append([v[theta[0]] for v in scalar])
                else:
                    q,=set(range(3))-set(theta)
                    factors.append([(-1)**q*v[q] for v in odd])
            value*=sum(map(prod,zip(*factors,strict=True)))
        coefficient+=n*value
        s,w=conjugate_word(word)
        conjugation[w]+=s*n
        conjugation[word]-=n
        for k,tr in enumerate(word):
            for l,(a,b,theta) in enumerate(tr):
                for new,old in generators:
                    if old not in theta or new in theta:
                        continue
                    t=tuple(new if j==old else j for j in theta)
                    sign=(-1)**sum(v>x for j,v in enumerate(t) for x in t[j+1:])
                    letter=(a,b,tuple(sorted(t)))
                    changed=tr[:l]+(letter,)+tr[l+1:]
                    o,w=canonical_multi(word[:k]+(changed,)+word[k+1:])
                    if o:
                        variations[new,old][w]+=n*o*sign
        total+=1
    if any(conjugation.values()) or any(any(v.values()) for v in variations.values()):
        raise ArithmeticError("An exact generator produces a nonzero weight component")
    if coefficient!=diagonals["source_cartan_coefficient"] or not coefficient:
        raise ArithmeticError("The literal native polynomial differs from the diagonal contraction")
    return {"leading_monomials":total,"cartan_coefficient":str(coefficient),"charge_conjugation":1,
            "flavour_generators_checked":[list(g) for g in generators],
            "generator_coordinates_with_contributions":[len(variations[g]) for g in generators]}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("repository","source","terminal","out"):
        parser.add_argument("--"+arg,type=Path,required=True)
    args=parser.parse_args()
    frame(args.repository)
    result=check(args.source,json.loads(args.terminal.read_bytes())["fifth_source"])
    args.out.write_text(json.dumps(result,indent=2)+"\n")
    print(result)
