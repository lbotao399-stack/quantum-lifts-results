"""Recover verified highest weights from ordinary weights by the flavour Weyl alternant."""
import argparse
from collections import Counter
from itertools import combinations, permutations
import json
from pathlib import Path
from zipfile import ZipFile


def inventory(two, three):
    with ZipFile(two) as archive:
        characters = json.loads(archive.read("characters.json"))
        old = json.loads(archive.read("review.json"))
        group,level = characters["group"],characters["level"]
        ordinary = {}
        for row in old["highest_weight_results"]:
            weight = tuple(row["weight"])
            b = weight[1]
            ordinary[weight] = Counter(dict(enumerate(row["cohomology"])))
            if b:
                ordinary[weight].update(ordinary[weight[0]+1,b-1,0])
    with ZipFile(three) as archive:
        reviews = json.loads(archive.read("review.json"))
        names = {"review.json"}
        for row in reviews:
            weight = tuple(row["weight"])
            filename = "-".join(map(str,weight))+".json"
            packet = json.loads(archive.read(filename))
            names.add(filename)
            if (row["group"]!=group or packet["group"]!=group or packet["level"]!=level
                    or packet["weight"]!=row["weight"] or row["dimensions"]!=packet["dimensions"]
                    or row["proper_lower"]!=packet["proper_lower"] or row["cohomology_upper"]!=packet["cohomology_upper"]
                    or not row["complete"] or row["proper_lower"]!=row["cohomology_upper"] or weight in ordinary):
                raise ValueError("Incompatible or incomplete ordinary-weight certificate")
            ordinary[weight] = Counter(dict(enumerate(row["proper_lower"])))
        if len(names)!=len(archive.namelist()) or set(archive.namelist())!=names:
            raise ValueError("The archive has extra or duplicate entries")
    highest,remaining = [],[]
    covered_blocks = 0
    for col in characters["columns"]:
        weight = tuple(col["weight"])
        signed = Counter()
        for order in permutations((2,1,0)):
            shifted = tuple(a+b-c for a,b,c in zip(weight,(2,1,0),order))
            if min(shifted)>=0:
                key = tuple(sorted(shifted,reverse=True))
                signed[key] += (-1)**sum(a<b for a,b in combinations(order,2))
        signed = {k:v for k,v in signed.items() if v}
        if not set(signed)<=ordinary.keys():
            remaining.append(weight)
            continue
        values = [sum(c*ordinary[w][s] for w,c in signed.items()) for s in range(len(col["blocks"]))]
        if any(v<0 or v>block["dimension"] for v,block in zip(values,col["blocks"])):
            raise ArithmeticError("The alternant gives an impossible highest-weight multiplicity")
        highest.append(dict(weight=weight,cohomology=values))
        covered_blocks += sum(block["dimension"]>0 for block in col["blocks"])
    return dict(group=group,level=level,highest=highest,unresolved_by_this_calculation=remaining,
                total_highest_weights=len(characters["columns"]),covered_nonempty_blocks=covered_blocks,
                total_nonempty_blocks=old["nonempty_highest_weight_spins"],
                independent_three_flavour_entries=sum(r["verified_entries"] for r in reviews))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--two",type=Path,required=True)
    p.add_argument("--three",type=Path,required=True)
    p.add_argument("--out",type=Path)
    args = p.parse_args()
    text = json.dumps(inventory(args.two,args.three),indent=2)+"\n"
    if args.out:
        args.out.write_text(text)
    else:
        print(text,end="")
