"""Recheck each basis and both full dressing images in its Cartan dual coordinates."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path
from zipfile import ZipFile

from flint import fmpz_mat, nmod_mat

from frontier import blocks
from low_levels import native
from orbit_level import check_letters, dimensions
from review_cartan_dressings import CoordinateCheck
from weight_columns import name


def inventories(archive, n, w):
    sizes = {}
    names = set(archive.namelist())
    missing = []
    for v in product(*(range(k+1) for k in w)):
        if v==w or not any(v):
            continue
        member = name(n,v)
        if member not in names:
            missing.append(v)
            continue
        parent = json.loads(archive.read(member))
        if tuple(parent["weight"]) != v:
            raise ValueError("Wrong parent charge")
        sizes[v] = {}
        for row in parent["rows"]:
            for s in row["sectors"]:
                if s["fortuitous_quotient"]:
                    raise ValueError("Unverified stable lift in a parent charge")
                if s["cohomology"]:
                    sizes[v][row["length"],s["parity"]] = s["cohomology"]
    for v in missing:
        partner = tuple(i-j for i,j in zip(w,v,strict=True))
        if partner not in sizes or sizes[partner] or partner in ((1,0,0,0,0),(0,1,0,0,0)):
            raise ValueError("A possible factor or a translation parent is missing")
    return sizes


def recipes(sizes, w, y, p):
    for v, blocks_left in sizes.items():
        u = tuple(i-j for i,j in zip(w,v,strict=True))
        if v > u or u not in sizes:
            continue
        for (k,c), count in blocks_left.items():
            other = y-k, p*c
            for i,j in product(range(count),range(sizes[u].get(other,0))):
                if v != u or (k,c,i) <= (*other,j):
                    yield (v,k,c,i,u,*other,j)
    for direction in (0,1):
        if w[direction]:
            parent = list(w)
            parent[direction] -= 1
            for i in range(sizes[tuple(parent)].get((y,p),0)):
                yield (direction,i)


def check_column(archive, n, w, dy, cert):
    theta = [i for i,x in enumerate(w[2:]) if x]
    letters = [(a,b,t) for a in range(w[0]+1) for b in range(w[1]+1)
               for k in range(len(theta)+1) for t in combinations(theta,k) if a or b or t]
    check = CoordinateCheck(archive,n,w,letters)
    sizes = inventories(archive,n,w)
    remaining = {p:sum(p*(-1)**y*f for (y,t),(_,f) in dy.items() if t==p) for p in (-1,1)}
    totals = Counter(registered_blocks=len(dy))
    sectors = set()
    for row in cert["nonzero_sectors"]:
        y,p,h = row["length"],row["parity"],row["dimension"]
        if h<=0 or (y,p) not in dy or p!=(-1)**y or (y,p) in sectors:
            raise ValueError("Repeated or nonphysical length/parity")
        sectors.add((y,p))
        keys = [check.monomial(code,(1+sum(w)).bit_length(),y) for code in row["monomials"]]
        basis = [tuple(tuple(v) if isinstance(v,list) else v for v in r) for r in row["basis"]]
        if len(basis)!=h or len(keys)!=h or len(set(keys))!=h or len(set(basis))!=h:
            raise ValueError("Invalid dual basis")
        keep = set(basis)
        selected = {}
        proper, translated = [], []
        for recipe in recipes(sizes,w,y,p):
            polynomial = check.selected_vector(recipe,y,p)
            coords = [polynomial.get(k,0) for k in keys]
            if recipe in keep:
                selected[recipe] = coords
            if any(coords):
                (proper if len(recipe)==8 else translated).append(coords)
        if set(selected)!=keep:
            raise ArithmeticError("The published representative is absent from the complete factor enumeration")
        det = int(nmod_mat([[x % 1000003 for x in selected[r]] for r in basis],1000003).det())
        pr = int(fmpz_mat(proper).rank()) if proper else 0
        tr = int(fmpz_mat(translated).rank()) if translated else 0
        if not det or (det,pr,tr,pr+tr-h)!=(row["determinant"],row["products"],row["translations"],row["intersection"]):
            raise ArithmeticError(("Independent determinant or dressing subspace differs",n,w,y,p))
        remaining[p] -= h
        totals.update(nonzero=1,dimension=h,products=pr,translations=tr,intersection=pr+tr-h)
    if any(remaining.values()):
        raise ArithmeticError("The native witnesses fail to attain both parity-refined Euler characteristics")
    for method in (check.vector, check.representative, check.sector, check.translation, check.evaluate, check.trace):
        method.cache_clear()
    return totals


def review(repository, data, base, path, n, level):
    native(repository)
    pins = dict(base_sha256=sha256(base.read_bytes()).hexdigest(),
                character_sha256=sha256((data/f"su{n}-cochains.csv.gz").read_bytes()).hexdigest())
    dims = dimensions(data,n,level)
    expected = {tuple(r[2:7]) for r in blocks(n,level) if r[1]==level}
    totals = Counter()
    seen = set()
    with ZipFile(base) as parents, ZipFile(path) as archive:
        scope = json.loads(archive.read("level.json"))
        if (scope["colours"],scope["level"],scope["inputs"],scope["prime"])!=(n,level,pins,1000003):
            raise ValueError("Archive inputs differ")
        members = [r["member"] for r in scope["representatives"]]
        if sorted(archive.namelist()) != sorted(members+["level.json"]) or len(members)!=len(set(members)):
            raise ValueError("Incomplete or duplicate charge members")
        for item in scope["representatives"]:
            r = json.loads(archive.read(item["member"]))
            w = tuple(r["weight"])
            orbit = {a+b for a in permutations(w[:2]) for b in permutations(w[2:])}
            if (r["colours"]!=n or r["inputs"]!=pins or len(item["orbit"])!=len(orbit)
                    or set(map(tuple,item["orbit"]))!=orbit or seen & orbit
                    or item["member"] != "-".join(map(str,w))+".json" or any(dims[v]!=dims[w] for v in orbit)):
                raise ValueError("The projected charge orbit differs from the native inventory")
            counts = check_column(parents,n,w,dims[w],r)
            totals.update({k:len(orbit)*t for k,t in counts.items()})
            seen.update(orbit)
            print(n,level,w,len(seen),flush=True)
    if seen!=expected or totals!=scope["dimensions"] or len(seen)!=scope["ordinary_charges"]:
        raise ArithmeticError("Incomplete whole-level witness inventory")
    return dict(colours=n,level=level,archive_sha256=sha256(path.read_bytes()).hexdigest(),
                ordinary_charges=len(seen),dominant_charges=len(members),dimensions=totals,
                native_letter_checks=check_letters(level))


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--base",type=Path,required=True)
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--colours",type=int,choices=(3,4),required=True)
    p.add_argument("--level",type=int,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    result=review(a.repository.resolve(),a.data,a.base,a.archive,a.colours,a.level)
    a.out.write_text(json.dumps(result,separators=(",",":"))+"\n")
