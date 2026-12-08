"""Reconstruct the translation generators by cumulative sums in each fixed exterior charge."""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

from cochain_dimensions import colour_traces
from degree_ten_census import digest, read
from orbit_level import dominant
from review_exact_window_charges import cycle_characters
from translation_ward import native_identities


def check(repository, data, window, packet):
    parent=read(window)
    result=read(packet)
    n=parent["colours"]
    previous=window.with_stem(window.stem+"-review")
    ward=data/"su-translation-ward.json"
    expected={p.name:digest(p) for p in (window,previous,ward)}
    if (result["input_sha256"]!=expected or read(previous)["packet_sha256"]!=expected[window.name]
            or (result["colours"],result["cutoff"])!=(n,parent["cutoff"])):
        raise ValueError("The native inputs or window differ")
    checked=native_identities(repository)
    saved=read(ward)["native_checks"]
    if checked!={k:saved[k] for k in ("lowering_differential","translation_commutators")}:
        raise ArithmeticError("The native translation commutators differ")
    colour_traces(repository)
    from exact_dims import character
    weights=defaultdict(set)
    rows={tuple(w):(h,s,p) for w,h,s,_,p,_ in parent["charges"]}
    for w in rows:
        weights[sum(w)].add(dominant(w))
    characters={}
    for degree,ws in weights.items():
        characters.update(cycle_characters(degree,sorted(ws),character))
    nonhooks={tuple(s):k for s,k in parent["diagram_product_quotients"] if len(s)>1 and s[1]>1}
    defects={tuple(s):k for s,k in parent["diagram_fortuity"]}
    # In a free module on the two translations, each generator contributes one
    # copy at every larger pair of dotted degrees, with the exterior charge fixed.
    generators=defaultdict(dict)
    levels=defaultdict(Counter)
    checks=[]
    for w,(h,stable,products) in sorted(rows.items(),key=lambda item:(sum(item[0][:2]),item[0])):
        a,b,*theta=w
        for i,j in ((1,0),(0,1)):
            lower=(a-i,b-j,*theta)
            if min(lower)>=0 and any(lower) and lower not in rows:
                raise ValueError("The classified region omits a translation parent")
        mult=characters[dominant(w)]
        outside=sum(mult.get(s,0)*k for s,k in nonhooks.items())
        defect=sum(m*defects[s] for s,m in mult.items())
        if h-stable!=defect or not 0<=outside<=min(defect,h-products):
            raise ArithmeticError("The independently projected quotient disagrees with finite ranks")
        basis=generators[tuple(theta)]
        translated=sum(k for (i,j),k in basis.items() if i<=a and j<=b)
        new=outside-translated
        if new<0:
            raise ArithmeticError("Earlier translation generators exceed the character")
        if new:
            basis[a,b]=new
        levels[2*sum(w)+a+b].update(charges=1,classical=h,fortuitous=defect,
                                   proper_modulo_stable=defect-outside,
                                   translated_modulo_stable_and_products=translated,quotient=new)
        if defect:
            checks.append([list(w),defect,defect-outside,translated,new])
    total={k:sum(counts[k] for counts in levels.values()) for k in next(iter(levels.values()))}
    if (result["nonzero_fortuitous_charges"]!=sorted(checks)
            or {str(j):dict(v) for j,v in levels.items()}!=result["levels"] or total!=result["total"]):
        raise ArithmeticError("The signed-cycle and translation decomposition differs")
    return dict(colours=n,packet_sha256=digest(packet),signed_cycle_weights=len(characters),
                native_identities=checked,total=total)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("repository","window","packet"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args=parser.parse_args()
    value=check(args.repository.resolve(),args.data,args.window,args.packet)
    raw=(json.dumps(value,indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes()!=raw:
        raise ArithmeticError("The independent translation receipt differs")
    print(value["total"])
