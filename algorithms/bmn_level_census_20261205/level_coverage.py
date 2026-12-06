"""List every level-30 highest weight and spin, with exact overlaps counted once."""
import argparse
import csv
import json
from pathlib import Path
from zipfile import ZipFile

from first_spin import checked as checked_first_spin
from highest_column import checked as checked_column, native_product_bounds
from middle_spins import checked as checked_middle
from spin_seven import verify_balanced
from spin_six import checked_rows
from three_flavour_inventory import inventory


def coverage(repository, folder, group):
    full = inventory(folder/f"{group}.zip",folder/f"three-{group}.zip",sorted(folder.glob(f"column-{group}-*.zip")))
    highest = {tuple(i["weight"]):i["cohomology"] for i in full["highest"]}
    with ZipFile(folder/f"{group}.zip") as archive:
        chars = json.loads(archive.read("characters.json"))
    if chars["level"] != 30 or chars["group"]!=group:
        raise ValueError("Unexpected census")
    with ZipFile(folder/"balanced.zip") as archive:
        top = json.loads(archive.read(group+"/top-review.json"))
        if group=="G2":
            scalar = json.loads(archive.read("G2/scalars-review.json"))
            if (scalar["rational_dimension"],scalar["verified_boundary_rank_lower"],scalar["cohomology_upper"])!=(7879,7879,0):
                raise ArithmeticError("Incomplete exceptional scalar component")
    if top["group"]!=group or top["weight"]!=[5,5,5] or top["number_of_flavour_columns"]!=27:
        raise ValueError("The balanced highest-weight comparison is missing")
    empty_spins = {r["spin"] for r in top["rows"] if r["complete"] and not r["cohomology_upper"]}
    if empty_spins!={8,9}:
        raise ValueError("The complete top two spin rows are required")
    with ZipFile(folder/"spin-seven.zip") as archive:
        boundary=json.loads(archive.read(group+"/boundary.json"))
        review=json.loads(archive.read(group+"/review.json"))
    verify_balanced(boundary,review,top,group)
    flavours=json.loads((folder/"spin-seven-flavours.json").read_bytes())
    row,=[r for r in flavours if r["group"]==group]
    seven={tuple(c["weight"]):c["highest"] for c in row["columns"]}
    if (row["level"]!=30 or row["spin"]!=7 or row["total_dimension"]!=80
            or len(seven)!=len(row["columns"]) or set(seven)!={tuple(c["weight"]) for c in chars["columns"]}):
        raise ValueError("Incomplete spin-seven flavour character")
    with ZipFile(folder/"spin-six.zip") as archive:
        six=checked_rows(archive,group,chars,seven)
    first_spin = {}
    adjacent = {}
    for path in sorted(folder.glob(f"first-spin-{group}-*.zip")):
        with ZipFile(path) as archive:
            weight, bounds = checked_first_spin(archive, group, chars)
        if path.stem != "first-spin-"+group+"-"+"-".join(map(str, weight)) or weight in first_spin:
            raise ValueError("Duplicate or mislabelled first-spin certificate")
        adjacent[weight] = {2: bounds["incoming_lower"]}
        if bounds["lower"] == bounds["upper"]:
            first_spin[weight] = bounds["lower"]
    native_products = native_product_bounds(folder, group, six)
    direct = {}
    for path in sorted(folder.glob(f"highest-{group}-*.zip")):
        with ZipFile(path) as archive:
            weight, bounds = checked_column(archive,group,chars,six,native_products)
        if path.stem != "highest-"+group+"-"+"-".join(map(str,weight)) or weight in direct:
            raise ValueError("Duplicate or mislabelled highest-weight column")
        direct[weight] = {s:r["lower"] for s,r in bounds.items() if r["lower"] == r["upper"]}
        ranks = adjacent.setdefault(weight, {})
        for spin, record in bounds.items():
            ranks[spin] = max(ranks.get(spin, 0), record["outgoing"])
    middle = {}
    for path in sorted(folder.glob(f"middle-{group}-*.zip")):
        with ZipFile(path) as archive:
            scope = json.loads(archive.read("scope.json"))
            w = tuple(scope["weight"])
            weight, bounds = checked_middle(archive, group, chars, adjacent.get(w, {}))
        if path.stem != "middle-"+group+"-"+"-".join(map(str, weight)) or weight in middle:
            raise ValueError("Duplicate or mislabelled middle-spin certificate")
        middle[weight] = {s:r["lower"] for s,r in bounds.items() if r["lower"] == r["upper"]}
    old = {}
    if group=="G2":
        path=repository/"data/N4_G2_BMN_j30_555_classical_20261118.csv"
        with path.open() as f:
            for row in csv.DictReader(f):
                s,d,out,inc,h,products = map(int,(row[k] for k in ("spin","dimension","outgoing_rank","incoming_rank",
                                                                    "cohomology_dimension","known_product_quotient_dimension")))
                if d-out-inc!=h or h!=products:
                    raise ArithmeticError("The archived singlet does not saturate with proper products")
                old[s]=(d,h)
    blocks=[]
    for column in chars["columns"]:
        w=tuple(column["weight"])
        for block in column["blocks"]:
            s,d=block["spin"],block["dimension"]
            known={}
            if not d:
                known["zero_cochains"]=0
            if w in highest:
                known["complete_flavour_column"]=highest[w][s]
            if s==0:
                known["scalar_boundary_proof"]=0
            if s==1 and w in first_spin:
                known["scalar_rank_spin_two_boundaries_and_products"]=first_spin[w]
            if s in empty_spins:
                known["balanced_top_spin"]=0
            if s==7:
                known["spin_seven_products"]=seven[w]
            if s==6 and w in six:
                known["spin_six_native_highest_weight"]=six[w]["cohomology_upper"]
            if s in direct.get(w,{}):
                known["native_highest_weight_and_integral_products"]=direct[w][s]
            if s in middle.get(w,{}):
                known["paired_highest_weight_boundaries"]=middle[w][s]
            if w==(5,5,5) and s in old:
                if old[s][0]!=d:
                    raise ArithmeticError("The archived singlet cochain dimension differs")
                known["archived_exceptional_singlet"]=old[s][1]
            values=set(known.values())
            if len(values)>1 or any(x<0 or x>d for x in values):
                raise ArithmeticError(("Incompatible certificates",w,s,known))
            blocks.append(dict(weight=w,spin=s,cochains=d,cohomology=next(iter(values),None),
                               fortuitous_quotient=0 if known else None,proper_product_quotient=0 if known else None,
                               certificates=list(known)))
    status={s:sum(b["cochains"]>0 and (b["cohomology"] is not None)==solved for b in blocks)
            for s,solved in (("solved",True),("open",False))}
    return dict(group=group,level=30,nonempty=len([b for b in blocks if b["cochains"]]),
                **status,blocks=blocks)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    rows=[coverage(a.repository,a.data,g) for g in ("G2","Sp3")]
    a.out.write_text(json.dumps(rows,separators=(",",":"))+"\n")
    for r in rows:
        print(r["group"],r["solved"],r["open"],r["nonempty"])
