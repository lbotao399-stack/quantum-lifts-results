"""Test the intersection of the two translations at the balanced mixed two-dot charge."""
import argparse
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

from bmn_sources import flavour_character, weight_multiplicity
from cartan_dressings import Diagonal, integral_classes
from cartan_level_span import compact_span
from degree_ten_census import digest, read
from low_levels import derivative, native, save
from orbit_level import dimensions, dominant
from orbit_representatives import basis, transported
from review_cartan_dressings import CoordinateCheck
from review_dressing_coefficients import sector_ranks
from schur_characters import branching
from schur_survivors import parity_index
from weight_columns import name


def calculate(repository, data, base):
    su = native(repository)
    names = ("su3-level23-span.zip", "su3-level23-span-review.json", "su3-degree11-rotations.json",
             "su3-dressing-characters.json", "su3-dressing-characters-review.json",
             "su3-cochains.csv.gz", "su3-level20-parents-review.json")
    pins = {k:digest(data/k) for k in names}
    review, eleven, ten, ten_review = [read(data/k) for k in names[1:5]]
    base_pin = digest(base)
    if (read(data/names[-1])["representative_sha256"] != base_pin or review["archive_sha256"] != pins[names[0]]
            or ten_review["packet_sha256"] != pins[names[3]] or eleven["level23"]["joint_quotient"]
            or eleven["level23"]["dimension"] != review["dimensions"]["dimension"]):
        raise ValueError("The reviewed level-23 bases or their parents differ")
    parent = (1,0,4,3,3)
    w = (1,1,*parent[2:])
    chart = Diagonal(3,w)
    with ZipFile(data/names[0]) as z:
        scope = json.loads(z.read("level.json"))
        sector = json.loads(z.read("-".join(map(str,parent))+".json"))
        if scope["inputs"] != dict(base_sha256=base_pin, character_sha256=pins[names[-2]]) or sector["inputs"] != scope["inputs"]:
            raise ValueError("The selected derivatives have different input trace recipes")
        vectors = basis(su,data,3,sector,base)
    common = next(layer for layer in ten["degrees"] if layer["degree"] == 10)
    types = branching((0,0,*parent[2:]))
    common_lengths = [sum(types.get(tuple(r["diagram"]),0)*r["cohomology"][y] for r in common["diagrams"])
                      for y in range(11)] + [0]
    # The source with dots (0,1) is obtained by swapping the two dotted species.
    archive = BytesIO()
    parents = {}
    with ZipFile(archive, "w") as z:
        for direction, degrees, permutation in ((0,(0,1),(1,0)), (1,(1,0),(0,1))):
            charge = (*degrees,*parent[2:])
            record = dict(colours=3, weight=charge, rows=transported(su,vectors,(permutation,(0,1,2))))
            parents[direction] = integral_classes(record)
            save(z,name(3,charge),record)

    rows = []
    with ZipFile(archive) as z:
        for (length,parity), values in sorted(vectors.items()):
            upper = 2*len(values)-common_lengths[length]
            def columns():
                for direction in (0,1):
                    for i,v in enumerate(parents[direction][length,parity]):
                        yield (direction,i), chart.expression(derivative(su,v,direction))
            primary = compact_span(columns(), chart, upper)
            check = CoordinateCheck(z,3,w,chart.basis)
            keys = [check.monomial(k,chart.width,length) for k in primary["monomials"]]
            labels = list(map(tuple,primary["basis"]))
            determinant, proper, translated = sector_ranks(check,keys,labels,labels,length,parity)
            if (proper != 0 or translated != len(keys) or len(keys) != len(labels)
                    or determinant != primary["determinant"] or not determinant or translated > upper):
                raise ArithmeticError("The independently differentiated Cartan polynomials disagree")
            rows.append(dict(length=length,parity=parity,single=len(values),common=common_lengths[length],
                             upper=upper,lower=translated,determinant=determinant,
                             monomials=primary["monomials"],basis=labels))
            print(length,upper,translated,determinant,flush=True)
            chart.word.cache_clear()
            chart.trace.cache_clear()
    present = {r["length"] for r in rows}
    if any(v and y not in present for y,v in enumerate(common_lengths)):
        raise ArithmeticError("The mixed charge omits a common translation parent")
    parity = parity_index(dimensions(data,3,23)[parent],11)
    if [sum(r["single"] for r in rows if r["parity"]==c) for c in (-1,1)] != parity:
        raise ArithmeticError("The translation parents do not exhaust the ordinary weight")

    # A polynomial GL(3) quotient of flavour degree ten vanishes if its balanced weight vanishes.
    domain = {v for v in dimensions(data,3,26) if v[:2] == (1,1)}
    balanced = []
    for shape in sorted({dominant(v)[2:] for v in domain}):
        h = weight_multiplicity(shape,w[2:])
        if h < 1 or flavour_character(shape)[w[2:]] != h:
            raise ArithmeticError("An allowed flavour representation escapes the balanced weight")
        balanced.append([shape,h])
    return dict(colours=3, level=26, weight=w, input_sha256=pins, base_sha256=base_pin,
                balanced_flavour_multiplicities=balanced, mixed_charges=len(domain), lengths=rows,
                saturated=all(r["lower"]==r["upper"] for r in rows))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--base", type=Path, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    a = p.parse_args()
    cert = calculate(a.repository.resolve(),a.data,a.base)
    raw = (json.dumps(cert,separators=(",",":"))+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes() != raw:
        raise ArithmeticError("The mixed two-dot determinants differ")
    print("saturated",cert["saturated"], flush=True)
