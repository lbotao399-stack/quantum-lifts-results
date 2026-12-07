"""Select literal Cartan coefficient minors of proper products without storing all their rows."""
import argparse
from functools import lru_cache
from hashlib import sha256
import json
from multiprocessing import get_context
from pathlib import Path
import random
from tempfile import NamedTemporaryFile

from cartan_dressings import Diagonal, archived_dressings, native_parents
from cartan_level_span import compact_span
from degree_ten_census import digest, read
from low_levels import native
from orbit_level import dimensions
from schur_survivors import parity_index


def product_minor(su, archive, n, w, y, parents, samples):
    chart = Diagonal(n, w)
    colours = n-1
    even_mask = sum(((1 << chart.width)-1) << (chart.width*colours*i) for i in range(len(chart.basis)))
    odd_mask = sum(1 << (colours*i) for i in range(len(chart.basis)))

    @lru_cache(maxsize=8192)
    def representative(key):
        even, odd = key
        lanes = sorted([((even >> (j*chart.width)) & even_mask, (odd >> j) & odd_mask)
                        for j in range(colours)], reverse=True)
        return (sum(e << (j*chart.width) for j,(e,o) in enumerate(lanes)),
                sum(o << j for j,(e,o) in enumerate(lanes)))

    def products():
        return archived_dressings(su, chart, archive, n, parents, w, y, (-1)**y, products_only=True)

    chosen = set()
    generator = random.Random(1795)
    for _, polynomial in products():
        keys = tuple(polynomial)
        for key in generator.sample(keys, min(samples,len(keys))):
            chosen.add(representative(key))

    def restricted():
        for label, polynomial in products():
            yield label, {k:c for k,c in polynomial.items() if k in chosen}

    if not chosen:
        return None
    result = compact_span(restricted(), chart, translation_limit=0)
    if result is None or result["dimension"] != result["products"] or result["translations"]:
        raise ArithmeticError("The selected minor contains a non-product column")
    return {key: result[key] for key in ("dimension","products","monomials","basis","determinant")}


def sector(repository, archive, n, w, y, samples):
    su = native(repository)
    parents = native_parents(archive,n,w,counts_only=True,products_only=True)
    return product_minor(su,archive,n,w,y,parents,samples)


def calculate(repository, data, archive, n, w, scratch, samples, length_samples=None):
    length_samples = dict(length_samples or {})
    if samples < 1 or any(y not in range(1,sum(w)+1) or size < 1 for y,size in length_samples.items()):
        raise ValueError("Invalid length or number of sampled coefficients")
    j = 2*sum(w)+sum(w[:2])
    dims = dimensions(data,n,j)[w]
    pins = dict(base_sha256=digest(archive), character_sha256=digest(data/f"su{n}-cochains.csv.gz"))
    package = Path(__file__).resolve().parent
    code = [digest(package/f) for f in (Path(__file__).name, "cartan_dressings.py", "cartan_level_span.py",
                                        "sparse_minor.py", "sparse_minor.cpp")]
    key = sha256(json.dumps([n,w,pins,code],sort_keys=True).encode()).hexdigest()
    folder = scratch/key
    folder.mkdir(parents=True,exist_ok=True)
    rows = []
    # The allocator can retain the preceding sparse matrix until process exit.
    with get_context("spawn").Pool(processes=1,maxtasksperchild=1) as worker:
        for y in range(1,sum(w)+1):
            if not dims[y,(-1)**y][1]:
                continue
            count = length_samples.get(y,samples)
            path = folder/f"{y}-{count}.json"
            if path.exists():
                result = read(path)
            else:
                result = worker.apply(sector,(repository,archive,n,w,y,count))
                with NamedTemporaryFile(mode="w",dir=folder,delete=False) as temp:
                    json.dump(result,temp,separators=(",",":"))
                Path(temp.name).replace(path)
            if result is not None:
                rows.append(dict(length=y,parity=(-1)**y,**result))
            print(w, y, result["products"] if result else 0, flush=True)
    ranks = [sum(r["products"] for r in rows if r["parity"] == p) for p in (-1,1)]
    record = dict(colours=n,level=j,weight=w,inputs=pins,samples_per_product=samples,products_lower=ranks,
                  signed_indices=parity_index(dims,sum(w)),nonzero_sectors=rows)
    if length_samples:
        record["samples_by_length"] = dict(sorted(length_samples.items()))
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--base",type=Path,required=True)
    parser.add_argument("--colours",type=int,choices=(3,4),required=True)
    parser.add_argument("--weight",type=int,nargs=5,required=True)
    parser.add_argument("--samples",type=int,default=4)
    parser.add_argument("--length-samples",nargs=2,type=int,metavar=("LENGTH","COUNT"),action="append",default=[])
    parser.add_argument("--scratch",type=Path,required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args = parser.parse_args()
    if args.samples < 1 or min(args.weight) < 0 or len(dict(args.length_samples)) != len(args.length_samples):
        parser.error("Nonnegative charges and a positive sample count are required")
    result = calculate(args.repository.resolve(),args.data,args.base,args.colours,tuple(args.weight),
                       args.scratch,args.samples,args.length_samples)
    raw = (json.dumps(result,separators=(",",":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The product coefficient minor differs")
    print(result["products_lower"], result["signed_indices"])
