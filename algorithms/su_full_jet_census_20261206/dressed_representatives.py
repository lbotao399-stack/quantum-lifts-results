"""Extend the finite trace representatives through a reviewed product and translation level."""
import argparse
from copy import copy
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

from level_extension import level_members, output_archive
from low_levels import native, save
from orbit_level import PERMUTATIONS, rename_weight
from orbit_representatives import basis, transported
from review_orbit_level import reviewed_cartan
from weight_columns import name


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def restore(repository, data, n, level, previous, factors, previous_receipt, destination):
    su = native(repository)
    span = data / f"su{n}-level{level}-span.zip"
    review_path = data / f"su{n}-level{level}-span-review.json"
    review = json.loads(review_path.read_bytes())
    lower = json.loads(previous_receipt.read_bytes())
    if (lower["colours"], lower["through"], lower["representative_sha256"]) != (n,level-1,digest(previous)):
        raise ValueError("The preceding ordinary-charge representatives differ")
    if (review["colours"], review["level"], review["archive_sha256"]) != (n,level,digest(span)):
        raise ValueError("The dressing archive did not pass its native review")
    old, new = level_members(n,level-1,0), level_members(n,level,level)
    seen = set()
    total = determinants = 0
    with output_archive(destination) as temp, ZipFile(previous) as prior, ZipFile(span) as source:
        scope = json.loads(source.read("level.json"))
        if scope["inputs"] != dict(base_sha256=digest(factors), character_sha256=digest(data/f"su{n}-cochains.csv.gz")):
            raise ValueError("The factors differ from the ones used for the selected dressings")
        if scope["dimensions"] != review["dimensions"] or scope["ordinary_charges"] != review["ordinary_charges"]:
            raise ValueError("The scope differs from the independently reviewed dressing ranks")
        with ZipFile(temp, "w") as out:
            for member in sorted(old):
                out.writestr(copy(prior.getinfo(member)), prior.read(member), compress_type=ZIP_DEFLATED, compresslevel=7)
            for entry in scope["representatives"]:
                record = json.loads(source.read(entry["member"]))
                w = tuple(record["weight"])
                if (record["colours"], record["inputs"]) != (n,scope["inputs"]):
                    raise ValueError("Different inputs in a representative block")
                vectors = basis(su, data, n, record, factors)
                coordinates = [dict(length=r["length"], parity=r["parity"], cartan=r["dimension"],
                                    cohomology=r["dimension"], coordinate_monomials=r["monomials"],
                                    determinant=r["determinant"]) for r in record["nonzero_sectors"]]
                identity = ((0,1),(0,1,2))
                native_rows = transported(su,vectors,identity)
                ranks = reviewed_cartan(n,w,dict(rows=native_rows),dict(colours=n, weight=w, rows=coordinates))
                determinants += len(ranks)
                orbit = {rename_weight(w,*p) for p in PERMUTATIONS}
                if orbit != set(map(tuple,entry["orbit"])) or len(orbit) != len(entry["orbit"]):
                    raise ValueError("The signed orbit differs from the declared ordinary charges")
                for v in sorted(orbit):
                    member = name(n,v)
                    if member in seen:
                        raise ValueError("Overlapping charge orbits")
                    seen.add(member)
                    perm = next(p for p in PERMUTATIONS if rename_weight(w,*p) == v)
                    rows = native_rows if v == w else transported(su,vectors,perm)
                    save(out, member, dict(weight=v, colours=n, rows=rows))
                    total += sum(ranks.values())
                print(n,level,w,len(seen),total,flush=True)
        if seen != new or total != review["dimensions"]["dimension"]:
            raise ArithmeticError("The transported basis misses an ordinary charge or a class")
        with ZipFile(temp) as out:
            if (out.testzip() or len(out.namelist()) != len(old|new) or set(out.namelist()) != old|new
                    or any(out.read(k) != prior.read(k) for k in old)):
                raise ArithmeticError("The extended archive failed ordinary-charge readback")
    return dict(colours=n, through=level, charges=len(seen), cohomology=total, determinants=determinants,
                representative_sha256=digest(destination), previous_sha256=digest(previous),
                factors_sha256=digest(factors), span_sha256=digest(span), review_sha256=digest(review_path))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--colours", type=int, choices=(3,4), required=True)
    parser.add_argument("--level", type=int, required=True)
    for option in ("repository", "previous", "factors", "previous-receipt", "out", "receipt"):
        parser.add_argument("--"+option, type=Path, required=True)
    args = parser.parse_args()
    result = restore(args.repository.resolve(), args.data, args.colours, args.level, args.previous,
                     args.factors, args.previous_receipt, args.out)
    args.receipt.write_text(json.dumps(result,separators=(",", ":"))+"\n")
    print(result,flush=True)
