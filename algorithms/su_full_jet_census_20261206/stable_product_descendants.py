"""Quotient the classified finite cohomology by stable classes, products and both dotted translations."""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

from degree_ten_census import digest, read
from schur_characters import branching


def calculate(window, data):
    census = read(window)
    review = window.with_stem(window.stem+"-review")
    ward = data/"su-translation-ward.json"
    if read(review)["packet_sha256"] != digest(window):
        raise ValueError("The stable ranks have a different review")
    n = census["colours"]
    diagrams = {tuple(shape): k for shape,k in census["diagram_product_quotients"]}
    fortuity = {tuple(shape): k for shape,k in census["diagram_fortuity"]}
    quotient = {(0,0,0,0,0): 0}
    levels = defaultdict(Counter)
    nonzero = []
    for v,h,stable,defect,products,_ in sorted(census["charges"], key=lambda r: (sum(r[0]),r[0])):
        w = tuple(v)
        types = branching(w)
        hooks = {s:m for s,m in types.items() if len(s)==1 or s[1]==1}
        if any(fortuity[s] for s in hooks) or h-stable != defect:
            raise ArithmeticError("The finite hook or stable rank has changed")
        # On a non-hook the stable image is contained in the proper products.
        # On a hook all classes are stable, including the quotient by products.
        proper_stable_codim = h-products-sum(m*diagrams[s] for s,m in hooks.items())
        if w in quotient or not 0 <= proper_stable_codim <= defect:
            raise ArithmeticError("Inconsistent joint stable and product rank")
        quotient[w] = proper_stable_codim
        a,b,*theta = w
        translated = 0
        for i,k,sign in ((1,0,1),(0,1,1),(1,1,-1)):
            parent = (a-i,b-k,*theta)
            if min(parent)>=0:
                translated += sign*quotient[parent]
        remaining = proper_stable_codim-translated
        if not 0 <= remaining <= proper_stable_codim:
            raise ArithmeticError("Invalid translation image on the quotient")
        counts=levels[2*sum(w)+a+b]
        counts.update(charges=1, classical=h, fortuitous=defect,
                      proper_modulo_stable=defect-proper_stable_codim,
                      translated_modulo_stable_and_products=translated, quotient=remaining)
        if defect:
            nonzero.append([w,defect,defect-proper_stable_codim,translated,remaining])
    total=Counter()
    for counts in levels.values():
        total.update(counts)
    return dict(colours=n,cutoff=census["cutoff"],
                input_sha256={p.name:digest(p) for p in (window,review,ward)},
                levels=dict(sorted(levels.items())),total=total,
                columns=["weight","fortuitous","proper_modulo_stable","translated_modulo_stable_and_products","quotient"],
                nonzero_fortuitous_charges=sorted(nonzero))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--window",type=Path,required=True)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args=parser.parse_args()
    record=calculate(args.window,args.data)
    raw=(json.dumps(record,separators=(",",":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes()!=raw:
        raise ArithmeticError("The joint quotient table differs")
    print(record["total"])
