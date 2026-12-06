"""Construct products, translations and separating Cartan coefficients at a full physical level."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from flint import fmpz_mat, nmod_mat

from cartan_dressings import Diagonal, PRIME, coefficient_rows, dressing_columns, native_parents, pivot_indices
from low_levels import native, save
from orbit_level import PERMUTATIONS, dimensions, dominant, rename_weight


def span(columns, labels, products, upper):
    if not columns:
        return None
    keys = coefficient_rows(columns, upper)
    if not keys:
        raise ArithmeticError("Nonzero diagonal polynomials lost every coefficient modulo the prime")
    entries = [[poly.get(key, 0) for poly in columns] for key in keys]
    matrix = nmod_mat([[v % PRIME for v in row] for row in entries], PRIME)
    basis = pivot_indices(matrix)
    det = int(nmod_mat([[row[j] % PRIME for j in basis] for row in entries], PRIME).det())
    if len(basis) != len(keys) or not det:
        raise ArithmeticError("The chosen dual coefficients fail to separate the cycles")
    proper = fmpz_mat([row[:products] for row in entries]).rank() if products else 0
    translations = fmpz_mat([row[products:] for row in entries]).rank() if products<len(columns) else 0
    return dict(dimension=len(keys), products=proper, translations=translations,
                intersection=proper+translations-len(keys), monomials=keys,
                basis=[labels[j] for j in basis], determinant=det)


def column(su, base, n, w, dy):
    diagonal = Diagonal(n, w)
    parents = native_parents(base,n,w)
    limit = {p:sum(p*(-1)**y*finite for (y,par),(_,finite) in dy.items() if par==p) for p in (-1,1)}
    remaining = limit.copy()
    rows = []
    for y in range(sum(w)+1):
        p = (-1)**y
        if not dy[y,p][1]:
            continue
        columns, labels, products = dressing_columns(su, diagonal, parents, w, y, p)
        record = span(columns, labels, products, remaining[p])
        if record is not None:
            remaining[p] -= record["dimension"]
            if remaining[p] < 0:
                raise ArithmeticError(("More independent cycles than the signed character", n, w, y, p))
            rows.append(dict(length=y, parity=p, **record))
    if any(remaining.values()):
        raise ArithmeticError(("Products and translations have not exhausted the signed character", n,w,remaining))
    diagonal.word.cache_clear()
    diagonal.trace.cache_clear()
    return dict(weight=w, colours=n, nonzero_sectors=rows)


def solve(repository, data, base, n, level, scratch, destination):
    su = native(repository)
    charges = dimensions(data,n,level)
    pins = dict(base_sha256=sha256(base.read_bytes()).hexdigest(),
                character_sha256=sha256((data/f"su{n}-cochains.csv.gz").read_bytes()).hexdigest())
    scratch.mkdir(parents=True, exist_ok=True)
    covered = set()
    totals = Counter()
    manifest = []
    for w in sorted({dominant(k) for k in charges}):
        tag = "-".join(map(str,w))+".json"
        path = scratch/tag
        if path.is_file():
            record = json.loads(path.read_bytes())
            if (record["colours"], tuple(record["weight"]),record["inputs"]) != (n,w,pins):
                raise ValueError("The existing charge has different inputs")
        else:
            record = column(su, base, n, w, charges[w])
            record["inputs"] = pins
            temp = path.with_suffix(".writing")
            temp.write_text(json.dumps(record,separators=(",",":"))+"\n")
            temp.replace(path)
        orbit = sorted({rename_weight(w,*s) for s in PERMUTATIONS})
        if any(v in covered or charges[v] != charges[w] for v in orbit):
            raise ArithmeticError("Overlapping or unequal charge orbit")
        covered.update(orbit)
        manifest.append(dict(member=tag, orbit=orbit))
        rows = record["nonzero_sectors"]
        totals["registered_blocks"] += len(orbit)*len(charges[w])
        totals["nonzero"] += len(orbit)*len(rows)
        for key in ("dimension","products","translations","intersection"):
            totals[key] += len(orbit)*sum(r[key] for r in rows)
        print(n,level,w,len(covered),len(charges),sum(r["dimension"] for r in rows),flush=True)
    if covered != set(charges):
        raise ArithmeticError("Missing ordinary charge")
    scope = dict(colours=n,level=level,prime=PRIME, inputs=pins, representatives=manifest,
                 dimensions=totals, ordinary_charges=len(charges))
    temp = destination.with_suffix(".writing")
    with ZipFile(temp, "w") as archive:
        for item in manifest:
            save(archive,item["member"],json.loads((scratch/item["member"]).read_bytes()))
        save(archive,"level.json",scope)
    temp.replace(destination)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--base", type=Path, required=True)
    p.add_argument("--colours", type=int, choices=(3,4), required=True)
    p.add_argument("--level", type=int, required=True)
    p.add_argument("--scratch", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    solve(a.repository.resolve(), a.data, a.base, a.colours, a.level, a.scratch, a.out)
