"""Recover SU(3) degree-eleven cohomology from Cartan-injective rotation multiplicities."""
import argparse
from collections import Counter, defaultdict
import json
from math import factorial, prod
from pathlib import Path
from zipfile import ZipFile

from bmn_taylor_descendants import weyl_shifts
from degree_ten_census import digest, read
from frontier import CUTOFFS, blocks
from level23_dressings import calculate as level23_dressings
from review_schur_census import coefficients
from schur_census import characters
from schur_characters import branching
from schur_survivors import diagram_indices, parity_index


def rotation_character(w, shapes):
    """Weyl extraction and independent restriction of symmetric-group characters."""
    from exact_dims import character, partitions
    mult = Counter()
    for shift, sign in weyl_shifts():
        other = tuple(v+k for v,k in zip(w,shift,strict=True))
        if min(other) >= 0:
            for shape,h in branching(other).items():
                mult[shape] += sign*h
    even = tuple(v for v in w[:2] if v)
    odd = tuple(v for v in w[2:] if v)
    def size(cycles):
        return factorial(sum(cycles))//prod(k**m*factorial(m) for k,m in Counter(cycles).items())
    terms = Counter()
    for a in partitions(sum(even)):
        for b in partitions(sum(odd)):
            union = tuple(sorted(a+b,reverse=True))
            terms[union] += (size(a)*character(even,a)*size(b)*character(odd,b)
                             * (-1)**(sum(b)-len(b)))
    order = factorial(sum(even))*factorial(sum(odd))
    for shape in shapes:
        numerator = sum(factor*character(shape,cycles) for cycles,factor in terms.items())
        if mult[shape] < 0 or order*mult[shape] != numerator:
            raise ArithmeticError(("The two rotation multiplicities differ",w,shape))
    return +mult


def calculate(repository, data, packets):
    cochains = data/"su3-cochains.csv.gz"
    extended = data/"su3-degree11-extended-census.json"
    image = data/"su3-degree11-image.json"
    hook = data/"su3-full-window-hooks.json"
    twelve = data/"su3-degree12-restriction.json"
    current = data/"su3-narrow-ward.json"
    dressed = data/"su3-level23-dressings.json"
    original, old_image, hooks, restriction, narrow, dressing = map(read,(extended,image,hook,twelve,current,dressed))
    if (old_image["input_sha256"][extended.name] != digest(extended)
            or hooks["input_sha256"][image.name] != digest(image)
            or any(int(q) <= 11 for q in hooks["additional_by_degree"])
            or restriction["input_sha256"][hook.name] != digest(hook)
            or narrow["input_sha256"][twelve.name] != digest(twelve)
            or old_image["input_sha256"][dressed.name] != digest(dressed)
            or level23_dressings(data) != dressing):
        raise ValueError("The preceding window or level-23 certificate differs")
    shapes, table = coefficients(11,repository)
    ordinary = characters(cochains,11)
    registered = {b[2:7] for b in blocks(3,CUTOFFS[3]) if b[-2:] == (0,1)}
    indices = {w:parity_index(ordinary[w],11) for w in registered if sum(w)==11}
    _, det, pairs = diagram_indices(shapes,table,indices)
    dimensions = dict(zip(shapes,pairs,strict=True))
    known = {tuple(r["diagram"]) for r in original["detected"]}
    if (det != original["character_determinant"] or any(dimensions[tuple(r["diagram"])] !=
            [r["negative"],r["positive"]] for r in original["detected"])):
        raise ArithmeticError("The prior parity-refined Schur multiplicities differ")
    proved = set(known)
    witnesses = []
    seen = set()
    inputs = {p.name:digest(p) for p in (cochains,extended,image,hook,twelve,current,dressed)}
    for packet,review in packets:
        result = read(review)
        with ZipFile(packet) as archive:
            scope = json.loads(archive.read("scope.json"))
            if (result["archive_sha256"] != digest(packet) or result["cochains_sha256"] != digest(cochains)
                    or result["colours"] != scope["colours"] or result["colours"] != 3
                    or result["minor_prime"] != scope["prime"] or result["check_prime"] == scope["prime"]
                    or [r["weight"] for r in result["weights"]] != scope["weights"]):
                raise ValueError("The two independent native calculations use different inputs")
        for row in result["weights"]:
            w = tuple(row["weight"])
            if w in seen or sum(w) != 11 or [b["length"] for b in row["lengths"]] != list(range(1,12)):
                raise ValueError("Repeated weight or incomplete degree-eleven column")
            seen.add(w)
            if any(b["kernel_upper"] != 0 or b["cochains"] != b["incoming"]+b["joint"] for b in row["lengths"]):
                raise ArithmeticError(("The Cartan bound does not prove injectivity",w))
            mult = rotation_character(w,shapes)
            # Diagonal evaluation of a length-Y trace has conjugation sign (-1)^Y.
            observed = Counter()
            for b in row["lengths"]:
                observed[(-1)**b["length"]] += b["cochains"]-b["incoming"]-b["outgoing"]
            if [observed[p] for p in (-1,1)] != [sum(m*dimensions[s][i] for s,m in mult.items()) for i in (0,1)]:
                raise ArithmeticError(("Native cohomology disagrees with its full rotation character",w))
            witnesses.append(dict(weight=w,negative=observed[-1],positive=observed[1],
                                  diagrams=[[s,m] for s,m in sorted(mult.items()) if s not in known]))
            proved.update(mult)
        inputs.update({p.name:digest(p) for p in (packet,review)})
    if not set(map(tuple,old_image["missing_at_level23"])) <= proved or any(min(dimensions[s])<0 for s in proved):
        raise ArithmeticError("The three level-23 image inequalities have not been replaced completely")

    exact = set()
    by_level = defaultdict(Counter)
    for w,idx in indices.items():
        j = 22+sum(w[:2])
        mult = branching(w)
        pair = [sum(m*dimensions[s][k] for s,m in mult.items() if s in proved) for k in (0,1)]
        complete = mult.keys() <= proved
        if complete:
            if pair != idx:
                raise ArithmeticError("An injective charge disagrees with its cochain indices")
            exact.add(w)
        by_level[j].update(charges=1,complete=int(complete),negative=pair[0],positive=pair[1])
    for prior in old_image["physical_levels"]:
        j = prior["level"]
        old = original["by_level"][str(j)]
        if any(by_level[j][p] < old[p]+gain for p,gain in zip(("negative","positive"),prior["additional_by_parity"],strict=True)):
            raise ArithmeticError("A previous lower bound in the same diagrams was lost")
    sum_eleven = sum(b["negative"]+b["positive"] for b in by_level.values())
    previous = old_image["degree_eleven_permanent_lower"]
    all_at_23 = original["physical"]["23"]["below_eleven"]+by_level[23]["negative"]+by_level[23]["positive"]
    evaluated = dressing["evaluated_images"]
    if (by_level[23]["complete"] != by_level[23]["charges"] or all_at_23 != evaluated["dimension"]
            or evaluated["products"]+evaluated["translations"]-evaluated["intersection"] != all_at_23):
        raise ArithmeticError("The complete classical dimension does not equal the independent dressing rank")
    arrows = defaultdict(Counter)
    for w in registered:
        j = 2*sum(w)+sum(w[:2])
        for r in range(1,min(w[2:])+1):
            target = (w[0]+r,w[1]+r,*(i-r for i in w[2:]))
            if target not in registered:
                raise ArithmeticError("A perturbative map leaves the registered physical level")
            arrows[j][r] += int(w[:2] != (0,0) and sum(target)>10 and target not in exact)
    return dict(colours=3,degree=11,cutoff=CUTOFFS[3],input_sha256=inputs,
                previous_diagrams=len(known),injective_diagrams=len(proved),total_diagrams=len(shapes),
                witnesses=witnesses,additional_diagrams=[dict(diagram=s,negative=dimensions[s][0],positive=dimensions[s][1])
                                                        for s in sorted(proved-known)],
                by_level=dict(sorted(by_level.items())),remaining_charge_arrows=dict(sorted(arrows.items())),
                level23=dict(charges=original["physical"]["23"]["registered_charges"],**evaluated,
                             product_quotient=all_at_23-evaluated["products"],joint_quotient=0,
                             cumulative_permanent=dressing["through_level23_lower"]),
                previous_degree_eleven_lower=previous,degree_eleven_permanent_lower=sum_eleven,
                increase=sum_eleven-previous,
                full_window_permanent_lower=narrow["full_window_permanent_lower"]+sum_eleven-previous)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--packet",nargs=2,type=Path,action="append",required=True,metavar=("ARCHIVE","REVIEW"))
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    a = p.parse_args()
    result = calculate(a.repository.resolve(),a.data,a.packet)
    raw = (json.dumps(result,indent=2)+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes() != raw:
        raise ArithmeticError("The degree-eleven rotation certificate differs")
    print(result["injective_diagrams"],result["degree_eleven_permanent_lower"],result["full_window_permanent_lower"])
