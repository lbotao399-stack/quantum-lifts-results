"""Recover verified highest weights from ordinary weights by the flavour Weyl alternant."""
import argparse
from collections import Counter
from itertools import combinations, permutations
import json
from pathlib import Path
from zipfile import ZipFile


def inventory(two, three, extra=()):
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
    compressed_entries = 0
    for path in extra:
        from compact_column import boundary_rank, quotient_lower
        with ZipFile(path) as archive:
            col=json.loads(archive.read("column.json"))
            weight=tuple(col["weight"])
            if col["group"]!=group or col["level"]!=level or weight in ordinary or not col["complete"]:
                raise ValueError("Duplicate or incomplete compact column")
            dims, ranks, products = col["dimensions"], col["outgoing"], col["products"]
            names={"column.json"}
            if len(ranks)!=len(dims) or len(products)!=len(dims) or ranks[:2]!=[0,dims[0]]:
                raise ValueError("Incomplete spin interval or scalar proof")
            checked=0
            for spin in range(2,len(dims)):
                f,g=f"{spin}.json",f"{spin}-review.json"
                names.update((f,g))
                packet=json.loads(archive.read(f))
                review=json.loads(archive.read(g))
                if boundary_rank(packet,review,group,weight,spin)!=ranks[spin]:
                    raise ArithmeticError("The ordinary column and the independent minor disagree")
                checked+=review["joint_coordinates"]
            upper=[d-out-inc for d,out,inc in zip(dims,ranks,ranks[1:]+[0])]
            lower=[len(r["witnesses"]) for r in products]
            joint_spins=col.get("noncommuting_product_spins",[])
            if joint_spins!=sorted(set(joint_spins)):
                raise ValueError("Duplicate noncommuting product spin")
            for spin in joint_spins:
                a,b=f"products-at-{spin}.json",f"products-at-{spin}-review.json"
                names.update((a,b))
                boundary=json.loads(archive.read(f"{spin+1}.json"))
                native=quotient_lower(json.loads(archive.read(a)),json.loads(archive.read(b)),
                                      boundary,group,weight,spin,dims,ranks)
                lower[spin]=max(lower[spin],native)
            if (len(names)!=len(archive.namelist()) or set(archive.namelist())!=names
                    or col["joint_coordinates"]!=checked or not lower==col["proper_lower"]==col["cohomology_upper"]==upper):
                raise ArithmeticError("The ordinary column is not saturated by proper products")
            ordinary[weight]=Counter(dict(enumerate(lower)))
            compressed_entries+=checked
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
                independent_three_flavour_entries=sum(r["verified_entries"] for r in reviews)+compressed_entries)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--two",type=Path,required=True)
    p.add_argument("--three",type=Path,required=True)
    p.add_argument("--extra",type=Path,nargs="*",default=[])
    p.add_argument("--out",type=Path)
    args = p.parse_args()
    text = json.dumps(inventory(args.two,args.three,args.extra),indent=2)+"\n"
    if args.out:
        args.out.write_text(text)
    else:
        print(text,end="")
