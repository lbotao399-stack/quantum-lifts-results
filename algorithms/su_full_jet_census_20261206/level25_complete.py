"""Check the balanced product determinants and close the three-colour level-25 dressing census."""
import argparse
from collections import Counter
from itertools import combinations, permutations
import json
from pathlib import Path
from zipfile import ZipFile

from bmn_sources import flavour_character, weight_multiplicity
from degree_ten_census import digest, read
from frontier import blocks
from low_levels import native
from orbit_level import dimensions, dominant
from review_cartan_dressings import CoordinateCheck
from review_dressing_coefficients import sector_ranks
from schur_survivors import parity_index
from taylor_dressing_characters import predecessor


def balanced_basis(base, w, packet, dims):
    colours = packet["colours"]
    if tuple(packet["weight"]) != w or colours not in (3,4):
        raise ValueError("The product packet has different colour or weight coordinates")
    theta = [k for k,x in enumerate(w[2:]) if x]
    letters = [(a,b,s) for a in range(w[0]+1) for b in range(w[1]+1)
               for k in range(len(theta)+1) for s in combinations(theta,k) if a or b or s]
    results = []
    with ZipFile(base) as parents:
        for row in packet["nonzero_sectors"]:
            y, par, size = row["length"], row["parity"], row["dimension"]
            if size != row["products"] or not size or par != (-1)**y:
                raise ValueError("The selected block is missing a proper-product basis")
            check = CoordinateCheck(parents, colours, w, letters)
            keys = [check.monomial(k,(sum(w)+1).bit_length(),y) for k in row["monomials"]]
            labels = []
            for v,k,c,i,u,l,e,j in row["basis"]:
                if (not any(v) or not any(u) or tuple(x+z for x,z in zip(v,u,strict=True)) != w
                        or k+l != y or c*e != par):
                    raise ValueError("Invalid proper-product degree, parity or length")
                labels.append((tuple(v),k,c,i,tuple(u),l,e,j))
            if len(keys) != size or len(set(keys)) != size or len(labels) != size or len(set(labels)) != size:
                raise ValueError("Repeated or incomplete minor")
            det, rank, _ = sector_ranks(check, keys, labels, labels, y, par,
                                        compact_parents=colours == 4)
            if rank != size or not det or det != row["determinant"]:
                raise ArithmeticError(("The signed product determinant differs",w,y))
            results.append(dict(length=y, parity=par, products=rank, determinant=det))
            print("product minor", w, y, rank, det, flush=True)
    totals = [sum(r["products"] for r in results if r["parity"]==s) for s in (-1,1)]
    if len({r["length"] for r in results}) != len(results) or totals != parity_index(dims,sum(w)):
        raise ArithmeticError("The selected product minors do not exhaust both cohomology parities")
    return results


def calculate(repository, data, base, packet, all_minors):
    native(repository)
    names = ("su3-level25-cohomology.json", "su3-level25-five-seven-dressings.json",
             "su3-degree11-complete.json", "su3-level22-parents-review.json",
             "su3-dressing-characters.json","su3-dressing-characters-review.json", "su3-cochains.csv.gz")
    exact, older, eleven, parents, characters, reviewed = [read(data/k) for k in names[:-1]]
    pins = {k:digest(data/k) for k in names}
    if (reviewed["packet_sha256"] != pins[names[4]] or parents["representative_sha256"] != digest(base)
            or exact["input_sha256"][names[2]] != pins[names[2]] or eleven["diagrams"] != 56
            or min(eleven["vanishing_through_level"].values()) < 25):
        raise ValueError("The complete native parents, classical upper bounds or formal page exclusions differ")
    known = {r["degree"]:{tuple(s["diagram"]):s["cohomology"] for s in r["diagrams"]}
             for r in characters["degrees"]}
    balanced = (2,1,3,3,2)
    dims = dimensions(data,3,25)
    domain = {w:d for w,d in dims.items() if sum(w[:2]) == 3}
    if set(domain) != {r[2:7] for r in blocks(3,25) if r[1]==25 and r[2]+r[3]==3}:
        raise ValueError("The physical charge list differs from the frozen inventory")
    # Every polynomial GL(2) x GL(3) summand contains this balanced weight.
    detections = []
    for w in sorted({dominant(v) for v in domain}):
        dot = int(w[1] <= balanced[0] <= w[0])
        theta = weight_multiplicity(w[2:],balanced[2:])
        if dot != 1 or theta < 1 or flavour_character(w[2:])[balanced[2:]] != theta:
            raise ArithmeticError("An allowed representation would escape the balanced weight")
        detections.append(dict(highest=w, balanced_multiplicity=theta))
    seen, total = set(), Counter()
    raw_checks, direct = [], []
    with ZipFile(packet) as z:
        scope = json.loads(z.read("level.json"))
        if ((scope["colours"],scope["level"],scope["charge_scope"],scope["prime"]) != (3,25,{"dotted_degree":3},1000003)
                or scope["inputs"] != dict(base_sha256=parents["representative_sha256"],character_sha256=pins[names[-1]])
                or scope.get("unreached_signed_indices") or scope["ordinary_charges"] != len(domain)):
            raise ValueError("The three-dot archive has a different scope or unresolved ranks")
        members = [r["member"] for r in scope["representatives"]]
        if sorted(z.namelist()) != sorted(["level.json",*members]) or len(set(members)) != len(members):
            raise ValueError("Missing or duplicated native product columns")
        for entry in scope["representatives"]:
            row = json.loads(z.read(entry["member"]))
            w = tuple(row["weight"])
            orbit = {a+b for a in permutations(w[:2]) for b in permutations(w[2:])}
            if (w != dominant(w) or orbit != set(map(tuple,entry["orbit"])) or seen&orbit
                    or not orbit <= domain.keys() or row["inputs"] != scope["inputs"] or row["colours"] != 3
                    or row.get("unreached_signed_index") or entry["member"] != "-".join(map(str,w))+".json"):
                raise ValueError("Incorrect dominant-charge representative")
            seen.update(orbit)
            if all_minors or w == balanced:
                direct.append(dict(weight=w, lengths=balanced_basis(base,w,row,domain[w])))
            lengths = {r["length"]:r for r in row["nonzero_sectors"]}
            if len(lengths) != len(row["nonzero_sectors"]):
                raise ValueError("Repeated three-dot length")
            h = [lengths[y]["dimension"] if y in lengths else 0 for y in range(12)]
            tr = [predecessor(known,w,(1,0),y)+predecessor(known,w,(0,1),y)-predecessor(known,w,(1,1),y)
                  for y in range(12)]
            for y,size in enumerate(h):
                r = lengths.get(y,{})
                if (size, tr[y], tr[y], (-1)**y) != (r.get("products",0),r.get("translations",0),
                                                       r.get("intersection",0),r.get("parity",(-1)**y)):
                    raise ArithmeticError(("The direct product or translation ranks disagree",w,y))
            for v in orbit:
                if parity_index(domain[v],11) != [sum(h[1::2]),sum(h[::2])]:
                    raise ArithmeticError("The signed native cochain character fails at an ordinary charge")
                total.update(registered_blocks=len(domain[v]), nonzero=len(lengths), dimension=sum(h),
                             products=sum(h),translations=sum(tr),intersection=sum(tr))
            raw_checks.append(dict(weight=w,orbit=len(orbit),cohomology_by_length=h,translations_by_length=tr))
    if seen != set(domain) or total != scope["dimensions"] or total["dimension"] != sum(
            exact["by_degree"]["11"][s] for s in ("negative","positive")):
        raise ArithmeticError("The native three-dot charges do not exhaust the complete level")
    complete = dict(charges=exact["ordinary_charges"],permanent=exact["permanent"],
                    products=total["products"]+exact["one_dot"]["products"],
                    translations=total["translations"]+exact["one_dot"]["translations"],
                    intersection=total["intersection"]+exact["one_dot"]["intersection"])
    for d in ("5","7"):
        old = older["by_dotted_degree"][d]
        for key in ("products","translations","intersection"):
            complete[key] += old[key]
    complete["joint_quotient"] = complete["permanent"] - complete["products"] - complete["translations"] + complete["intersection"]
    if complete["joint_quotient"] != older["total"]["fortuitous"] or complete["joint_quotient"] != 6:
        raise ArithmeticError("The primitive dimension exceeds the separated rectangle")
    complete["stable_image"] = complete["permanent"] - complete["joint_quotient"]
    return dict(colours=3,level=25,input_sha256=pins,three_dot_archive_sha256=digest(packet),
                parent_sha256=parents["representative_sha256"],all_minors=all_minors,
                balanced_weights=detections,independent_product_minors=direct,dominant_charges=raw_checks,
                three_dot=dict(charges=len(domain),**total),full=complete)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--base", type=Path, required=True)
    p.add_argument("--packet", type=Path, required=True)
    p.add_argument("--all-minors", action="store_true")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = p.parse_args()
    record = calculate(args.repository.resolve(),args.data,args.base,args.packet,args.all_minors)
    raw = (json.dumps(record,indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif raw != args.verify.read_bytes():
        raise ArithmeticError("The complete level-25 census differs")
    print(record["full"],flush=True)
