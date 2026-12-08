"""Determine proper products, translations and their intersection in all 390 level-23 charges."""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

from bmn_sources import flavour_character, weight_multiplicity
from degree_ten_census import digest, read
from level26_translations import parent_lengths
from orbit_level import dimensions, dominant
from schur_characters import branching
from schur_survivors import parity_index


def lower_characters(small, nine):
    if small["columns"] != ["stable_cochains","finite_cochains","cohomology","stable_image","products"]:
        raise ValueError("Unexpected low-degree character columns")
    result = {}
    for layer in small["degrees"]:
        for s,v in zip(layer["diagrams"],layer["multiplicities"],strict=True):
            h,stable,p = (sum(v[i::5]) for i in (2,3,4))
            if stable != h:
                raise ArithmeticError("A low-degree class is outside the stable image")
            result[tuple(s)] = (h,p)
    for r in nine["diagrams"]:
        result[tuple(r["diagram"])] = sum(r["cohomology"]),sum(r["products"])
    return result


def at_weight(characters, w):
    h = p = 0
    for shape,m in branching(w).items():
        size,proper = characters[shape]
        h += m*size
        p += m*proper
    return h,p


def calculate(data):
    names = ("su4-level23-all-charges.json","su4-level23-one-dot.json","su4-level23-three-dot-products.json",
             "su4-level23-three-dot-products-review.json","su4-schur8.json","su4-dressing-characters.json",
             "su4-dressing-characters-review.json","su-translation-ward.json","su4-cochains.csv.gz",
             "su4-level20-span.zip","su4-level20-span-review.json","su4-level20-parents-review.json")
    pins = {f:digest(data/f) for f in names}
    census,one,three,review,small,dress,checked,ward = [read(data/f) for f in names[:8]]
    w0 = (2,1,3,2,2)
    if (census["input_sha256"][names[8]] != pins[names[8]]
            or one["input_sha256"][names[0]] != pins[names[0]] or one["products"] != one["cohomology"]
            or checked["packet_sha256"] != pins[names[5]] or dress["input_sha256"][names[4]] != pins[names[4]]
            or review["packet_sha256"] != pins[names[2]] or review["inputs"] != three["inputs"]
            or review["inputs"]["base_sha256"] != read(data/names[-1])["representative_sha256"]
            or review["inputs"]["character_sha256"] != pins[names[8]]
            or any((r["colours"],r["level"],tuple(r["weight"])) != (4,23,w0) for r in (three,review))
            or any(ward["input_sha256"][k] != pins[k] for k in (names[4],names[5],names[10]))
            or census["exact_charges"] != len(census["charges"])):
        raise ValueError("The complete cohomology, product or Ward inputs differ")
    cols = dimensions(data,4,23)
    ranks = [sum(r["products"] for r in review["lengths"] if r["parity"]==p) for p in (-1,1)]
    if (ranks != review["products_lower"] or ranks != three["products_lower"]
            or ranks != parity_index(cols[w0],10)):
        raise ArithmeticError("The three-dot balanced charge has an unresolved product quotient")
    detections = []
    for v in sorted({dominant(w) for w in cols if sum(w[:2]) == 3}):
        m = weight_multiplicity(v[2:],w0[2:])
        if not v[1] <= w0[0] <= v[0] or m < 1 or flavour_character(v[2:])[w0[2:]] != m:
            raise ArithmeticError("A three-dot representation escapes the balanced charge")
        detections.append(dict(highest=v,balanced_multiplicity=m))
    nine, = (r for r in dress["degrees"] if r["degree"]==9)
    lower = lower_characters(small,nine)
    parent17 = {w:at_weight(lower,w) for w in dimensions(data,4,17)}
    parent20 = [parent_lengths(data,20,pins,products=bool(i),colours=4) for i in range(2)]
    native = {tuple(r["weight"]):r for r in census["charges"]}
    if native.keys() != cols.keys() or len(native) != len(census["charges"]):
        raise ValueError("The native level-23 inventory differs")
    results, by_degree = [], defaultdict(Counter)
    for w,row in sorted(native.items()):
        q = sum(w)
        h = row["negative"] + row["positive"]
        if not row["exact"] or parity_index(cols[w],q) != [row["negative"],row["positive"]]:
            raise ArithmeticError("The native parity dimensions differ")
        if q in (8,9):
            hh,p = at_weight(lower,w)
            if hh != h:
                raise ArithmeticError("A low-degree cohomology character differs")
        elif q in (10,11):
            p = h
        else:
            raise ValueError("Unexpected level-23 Taylor degree")
        a,b,*theta = w
        common = parent17[a-1,b-1,*theta] if a and b else (0,0)
        translated = []
        for i,table in enumerate(parent20):
            left = table[a-1,b,*theta].total() if a else 0
            right = table[a,b-1,*theta].total() if b else 0
            translated.append(left+right-common[i])
        tr,intersection = translated
        quotient = h-p-tr+intersection
        if not 0 <= intersection <= min(p,tr) or quotient != 0:
            raise ArithmeticError(("A classical class escapes products and dotted translations",w))
        by_degree[q].update(charges=1,cohomology=h,products=p,translations=tr,intersection=intersection)
        results.append([w,h,p,tr,intersection,quotient])
    total = sum(by_degree.values(), Counter())
    if (len(results) != 390 or total["cohomology"] != census["exact_dimension"]
            or by_degree[8]["products"] != small["levels"]["23"]["products"]
            or by_degree[9]["products"] != nine["by_level"]["23"]["products"]
            or any(by_degree[11][k] != one[k] for k in ("cohomology","products","translations","intersection"))
            or any(total[k] != ward["by_colours"]["4"]["23"][k] for k in ("translations","intersection"))):
        raise ArithmeticError("The independent whole-level or degree totals differ")
    return dict(colours=4,level=23,input_sha256=pins,three_dot_highest_weights=detections,
                by_degree=dict(sorted(by_degree.items())),totals=dict(total,stable_image=total["cohomology"],joint_quotient=0),
                columns=["weight","cohomology","products","translations","intersection","joint_quotient"],
                charges=results)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    a=p.parse_args()
    result=calculate(a.data)
    raw=(json.dumps(result,separators=(",",":"))+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes()!=raw:
        raise ArithmeticError("The full level-23 product census differs")
    print(result["totals"],flush=True)
