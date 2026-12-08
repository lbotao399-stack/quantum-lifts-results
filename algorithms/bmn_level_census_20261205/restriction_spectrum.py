"""Determine the colour Cartan image on a complete spin row by native and coefficient minors."""
import argparse
import csv
import json
from pathlib import Path
from zipfile import ZipFile

from cartan_character import calculate as cartan_target
from flavour_spectrum import calculate as cohomology_spectrum, flavour_weights
from highest_product_minor import run as cartan_products
from middle_spins import read
from review_product_restriction import review as verify_relations


def restriction_row(repository, folder, group, level, row, target):
    spin = row["spin"]
    domain = dict(row["highest"])
    codomain = dict(target["highest"])
    blocks = []
    for w in sorted(set(domain) | set(codomain), reverse=True):
        h, ambient = domain.get(w,0), codomain.get(w,0)
        detail = {}
        tag = group+"-"+"-".join(map(str,w))
        native = None
        path = folder/("native-products-"+tag+".json")
        middle = folder/("middle-"+tag+".zip")
        if spin==5 and path.exists():
            native = json.loads(path.read_bytes())
        if spin==3 and middle.exists():
            with ZipFile(middle) as z:
                _,_,candidate = read(z)
            if candidate is not None and "incoming_rank" in candidate:
                native = candidate
        if min(h,ambient)==0:
            rank = 0
        elif native is not None and native["product_rank"]==h:
            if (native["group"],tuple(native["weight"]),native["spin"])!=(group,w,spin):
                raise ArithmeticError("The native product basis belongs to a different sector")
            checked = verify_relations(repository,native)
            rank = checked["rank"]
            detail = dict(coefficient_columns=checked["columns"],coefficient_determinant=checked["determinant"],
                          noncommuting_determinant=native["determinant"])
        else:
            products = cartan_products(repository,group,w,spin,16)
            rank = products["rank"]
            if rank != min(h,ambient):
                raise ArithmeticError(("An exact upper bound on the restriction image is still needed",
                                       group,w,spin,h,rank,ambient))
            detail = dict(coefficient_determinant=products["determinant"])
        if not 0<=rank<=min(h,ambient):
            raise ArithmeticError("The restriction image exceeds a certified dimension")
        dimension = sum(flavour_weights(w).values())
        blocks.append(dict(weight=list(w),dimension=dimension,source=h,target=ambient,rank=rank,**detail))
    image = sum(b["rank"]*b["dimension"] for b in blocks)
    if (sum(b["source"]*b["dimension"] for b in blocks)!=row["dimension"] or
            sum(b["target"]*b["dimension"] for b in blocks)!=target["dimension"]):
        raise ArithmeticError("The restriction source or target character did not reassemble")
    return dict(group=group,level=level,spin=spin,source=row["dimension"],target=target["dimension"],
                rank=image,kernel=row["dimension"]-image,cokernel=target["dimension"]-image,blocks=blocks)


def calculate(repository, folder, group, spin=None):
    source = cohomology_spectrum(repository, folder, group)
    level = source["level"]
    rows = {r["spin"]: r for r in source["complete_rows"]}
    target = {r["spin"]: r for r in cartan_target(group)["rows"]}
    if spin is not None:
        if spin not in rows:
            raise ValueError(f"No complete cohomology row for {group} at spin label {spin}")
        return restriction_row(repository, folder, group, level, rows[spin], target[spin])
    if not source["complete"] or rows.keys() != target.keys():
        raise ValueError(f"The full restriction calculation requires all {group} cohomology blocks")
    result = [restriction_row(repository, folder, group, level, r, target[s]) for s,r in sorted(rows.items())]
    totals = {key:sum(r[key] for r in result) for key in ("source","target","rank","kernel","cokernel")}
    # Colour Weyl inversion acts by the letter-length parity on every Cartan cochain.
    counts = {}
    for r in result:
        sign = (-1)**(level//2-r["spin"])
        if sign < 0 and r["target"]:
            raise ArithmeticError("A colour Cartan invariant has odd letter length")
        for block in r["blocks"]:
            w = tuple(block["weight"])
            image, kernel_index = counts.get(w, (0,0))
            counts[w] = (image+block["rank"], kernel_index+sign*(block["source"]-block["rank"]))
    comparisons = []
    with (repository/"data/N4_Sp3_G2_BMN_j30_direct_index_20261117.csv").open() as f:
        for old in csv.DictReader(f):
            if old["group"] != group or int(old["level"]) != level:
                continue
            w = tuple(map(int, old["highest_weight"].split(",")))
            image, kernel_index = counts.get(w, (0,0))
            lower = int(old["cartan_product_rank_lower_bound"])
            upper = int(old["index_difference_upper_bound"])
            index = int(old["exact_parity_index"])
            if lower+upper != index or image+kernel_index != index or image < lower or kernel_index > upper:
                raise ArithmeticError(("The native restriction contradicts the archived parity bound", group, w))
            comparisons.append(dict(weight=w, prior_image_lower=lower, rank=image,
                                    prior_kernel_index_upper=upper, kernel_length_index=kernel_index))
    if [tuple(r["weight"]) for r in sorted(comparisons, key=lambda r:r["weight"])] != [
            w for w,_ in source["compared_length_parity_indices"]]:
        raise ArithmeticError("The archived comparison weights differ")
    return dict(group=group, level=level, **totals, rows=result, parity_comparisons=comparisons)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",required=True,type=Path)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--group",choices=("G2","Sp3"),required=True)
    scope=p.add_mutually_exclusive_group(required=True)
    scope.add_argument("--spin",type=int)
    scope.add_argument("--all-spins",action="store_true")
    o=p.add_mutually_exclusive_group(required=True)
    o.add_argument("--out",type=Path)
    o.add_argument("--verify",type=Path)
    a=p.parse_args()
    result=calculate(a.repository.resolve(),a.data.resolve(),a.group,a.spin)
    raw=(json.dumps(result,separators=(",",":"))+"\n").encode()
    if a.verify:
        if raw!=a.verify.read_bytes():
            raise ArithmeticError("The colour-restriction spectrum differs")
    else:
        a.out.write_bytes(raw)
    print({k:v for k,v in result.items() if k not in ("blocks","rows","parity_comparisons")})
