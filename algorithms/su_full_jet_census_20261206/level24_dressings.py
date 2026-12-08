"""Join the derivative-free and positive-dotted SU(3) quotients at physical level 24."""
import argparse
from collections import Counter
import json
from pathlib import Path
from zipfile import ZipFile

from bmn_sources import SOURCE_BLOBS, flavour_character, highest_columns, native_factors, weight_multiplicity
from degree_ten_census import digest, read
from orbit_level import PERMUTATIONS, dimensions, rename_weight
from schur_characters import branching


def calculate(repository, data, source):
    paths = {s:data/("su3-"+s) for s in (
        "cochains.csv.gz","degree10-census.json","degree11-extended-census.json",
        "degree11-level24-rotations.json","bmn-sources.json","level21-parents-review.json",
        "level24-dotted-span.zip","level24-dotted-span-review.json",
        "pure-dotted-primitive.json","pure-dotted-primitive-review.json")}
    ten = read(paths["degree10-census.json"])
    prior = read(paths["degree11-extended-census.json"])
    rotation = read(paths["degree11-level24-rotations.json"])
    bmn = read(paths["bmn-sources.json"])
    parents = read(paths["level21-parents-review.json"])
    check = read(paths["level24-dotted-span-review.json"])
    primitive = read(paths["pure-dotted-primitive.json"])
    independent = read(paths["pure-dotted-primitive-review.json"])
    balanced = (2,2,2,2,2)
    residuals = {"2-2-2-2-2.json":[1,0]}
    if (independent["certificate_sha256"]!=digest(paths["pure-dotted-primitive.json"])
            or independent["stable_cohomology"]!=0 or primitive["length"]!=7 or primitive["parity"]!=-1
            or independent["cartan_coefficient"]!=primitive["cartan_coefficient"]
            or primitive["diagram_dimensions_by_level"]["24"]!=1 or primitive["diagram"]!=[5,5]
            or branching(balanced).get(tuple(primitive["diagram"]))!=1
            or check["unreached_signed_indices"]!=residuals):
        raise ValueError("The missing length-seven class has not been independently separated")
    native = dimensions(data,3,24)
    pure = {w for w in native if not any(w[:2])}
    dotted = set(native)-pure
    proved = {tuple(r["diagram"]) for r in prior["detected"]+rotation["additional_diagrams"]}
    if (bmn["upstream_git_blob"] != SOURCE_BLOBS[3]
            or bmn["native_character_sha256"] != digest(paths["cochains.csv.gz"])
            or len(ten["degree_ten"]["detected"]) != ten["degree_ten"]["diagram_count"]
            or rotation["input_sha256"]["su3-degree11-extended-census.json"] != digest(paths["degree11-extended-census.json"])
            or rotation["by_level"]["24"]["complete"] != sum(sum(w)==11 for w in dotted)
            or any(rotation["remaining_charge_arrows"]["24"].values())
            or any(sum(w)>11 or (sum(w)==11 and not branching(w).keys()<=proved) for w in dotted)):
        raise ValueError("A classical upper bound or a page exclusion is missing at this level")
    if ((parents["colours"],parents["through"]) != (3,21)
            or parents["previous_sha256"] != read(data/"su3-level20-parents-review.json")["representative_sha256"]
            or parents["span_sha256"] != digest(data/"su3-level21-span.zip")
            or parents["review_sha256"] != digest(data/"su3-level21-span-review.json")
            or parents["factors_sha256"] != read(data/"su3-level18-parents-review.json")["representative_sha256"]):
        raise ValueError("The finite trace parent basis differs")
    archive_path = paths["level24-dotted-span.zip"]
    if (check["archive_sha256"] != digest(archive_path) or check["charge_scope"] != "positive_dotted_degree"
            or (check["colours"],check["level"],check["ordinary_charges"]) != (3,24,len(dotted))):
        raise ValueError("The dotted dressing packet has not passed its native review")
    totals, seen = Counter(), set()
    with ZipFile(archive_path) as archive:
        scope = json.loads(archive.read("level.json"))
        pins = dict(base_sha256=parents["representative_sha256"],character_sha256=digest(paths["cochains.csv.gz"]))
        if (scope["inputs"] != pins or scope["charge_scope"] != check["charge_scope"] or scope["prime"] != 1000003
                or scope["unreached_signed_indices"] != residuals):
            raise ValueError("The selected dressings use different inputs")
        for entry in scope["representatives"]:
            packet = json.loads(archive.read(entry["member"]))
            w = tuple(packet["weight"])
            orbit = {rename_weight(w,*p) for p in PERMUTATIONS}
            if (not orbit<=dotted or orbit & seen or sorted(orbit)!=sorted(map(tuple,entry["orbit"]))
                    or packet["inputs"]!=pins or packet["colours"]!=3):
                raise ValueError("Incorrect dotted orbit")
            seen.update(orbit)
            by_parity = Counter()
            for row in packet["nonzero_sectors"]:
                h,p,t,i = (row[k] for k in ("dimension","products","translations","intersection"))
                if h!=p+t-i or not 0<=i<=min(p,t) or row["parity"]!=(-1)**row["length"]:
                    raise ArithmeticError("Inconsistent dressing dimensions")
                by_parity[row["parity"]] += h
                totals.update(dimension=len(orbit)*h,products=len(orbit)*p,translations=len(orbit)*t,
                              intersection=len(orbit)*i,nonzero=len(orbit))
            for v in orbit:
                for c in (-1,1):
                    missing = int(v==balanced and c==primitive["parity"])
                    if sum(c*(-1)**y*row[1] for (y,p),row in native[v].items() if p==c) != by_parity[c]+missing:
                        raise ArithmeticError(("The lower and upper cohomology dimensions differ",v,c))
                totals["registered_blocks"] += len(native[v])
    if seen!=dotted or totals!=check["dimensions"] or totals!=scope["dimensions"]:
        raise ArithmeticError("Incomplete positive-dotted inventory")

    columns = {w:rows for w,rows in highest_columns(source,3).items() if sum(w)==12}
    factors = native_factors(repository,3)
    maximum = max(sum(w) for w,_ in factors)
    if maximum >= 12:
        raise ValueError("A single derivative-free graviton can reach the target degree")
    derivative_free = Counter()
    for w in sorted(pure):
        mult = {v:weight_multiplicity(v,w[2:]) for v in columns}
        if any(m!=flavour_character(v)[w[2:]] for v,m in mult.items()):
            raise ArithmeticError("The two pure-flavour characters differ")
        for y in range(13):
            spin = 12-y
            dim,outgoing,incoming,joint,h,grav = (
                sum(m*columns[v][spin][i] for v,m in mult.items() if spin<len(columns[v])) for i in range(6))
            if (dim!=sum(native[w][y,p][1] for p in (-1,1)) or dim-incoming-outgoing!=h
                    or joint-incoming!=h or h!=grav):
                raise ArithmeticError(("The derivative-free graviton saturation failed",w,y))
            derivative_free.update(dimension=h,products=h,registered_blocks=2,nonzero=int(h>0))
    pure_count = derivative_free["dimension"]
    if (pure_count!=bmn["by_level"]["24"]["classical"] or len(pure)!=bmn["by_level"]["24"]["ordinary_charges"]
            or check["dimensions"]["dimension"]+1 != prior["physical"]["24"]["below_eleven"]
               +sum(rotation["by_level"]["24"][k] for k in ("positive","negative"))):
        raise ArithmeticError("The two disjoint face totals disagree with their independent counts")
    # The rectangular summand supplies the unique class outside the two dressing images.
    totals["dimension"] += 1
    total = totals+derivative_free
    dimension = total["dimension"]
    return dict(colours=3,level=24,input_sha256={p.name:digest(p) for p in paths.values()},
                derivative_free_source_blob=SOURCE_BLOBS[3],maximum_single_graviton_degree=maximum,
                dotted=dict(charges=len(dotted),**totals),
                derivative_free=dict(charges=len(pure),translations=0,intersection=0,**derivative_free),
                full=dict(charges=len(native),**total,product_quotient=dimension-total["products"],
                          joint_quotient=dimension-total["products"]-total["translations"]+total["intersection"],
                          fortuitous=1,permanent=dimension,
                          cumulative_permanent=rotation["level23"]["cumulative_permanent"]+dimension))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--source",type=Path,required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    a = p.parse_args()
    record = calculate(a.repository.resolve(),a.data,a.source)
    raw = (json.dumps(record,indent=2)+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes()!=raw:
        raise ArithmeticError("The full level-24 quotient differs")
    print(record["full"])
