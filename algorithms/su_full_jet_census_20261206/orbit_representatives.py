"""Restore the finite trace representatives of an orbit-compressed level for use as parents."""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from math import lcm
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

from cartan_dressings import native_parents
from level_extension import level_members, output_archive
from low_levels import derivative, multiply, native, save
from orbit_level import PERMUTATIONS, rename_weight, rename_word
from review_orbit_level import reviewed_cartan
from weight_columns import classes, name


def basis(su, data, n, record, parent_archive=None):
    if "rows" in record:
        return classes(record)
    w = tuple(record["weight"])
    if parent_archive is None:
        parent_archive = data / f"su{n}-through16.zip"
    parents = native_parents(parent_archive, n, w)
    result = {}
    for row in record["nonzero_sectors"]:
        length, parity = row["length"], row["parity"]
        vectors = []
        for recipe in row["basis"]:
            if len(recipe) == 2:
                direction, index = recipe
                v = list(w)
                v[direction] -= 1
                vector = derivative(su, parents[tuple(v)][length, parity][index], direction)
            else:
                a, y, p, i, b, z, c, k = recipe
                if (tuple(x+t for x,t in zip(a,b,strict=True)), y+z, p*c) != (w,length,parity):
                    raise ArithmeticError("The product label has the wrong charge, length or parity")
                vector = multiply(su, parents[tuple(a)][y,p][i], parents[tuple(b)][z,c][k])
            if not vector:
                raise ArithmeticError("A certified dressing has zero leading trace")
            vectors.append(vector)
        dimension = row["dimension"] if "dimension" in row else row["cohomology"]
        if len(vectors) != dimension or row.get("cartan_lower", dimension) != dimension or not row["determinant"]:
            raise ArithmeticError("The lower-level dressing basis is incomplete")
        result[length,parity] = vectors
    return result


def transported(su, vectors, permutation):
    inverse = tuple(tuple(p.index(i) for i in range(len(p))) for p in permutation)
    rows = []
    for y in sorted({y for y,_ in vectors}):
        words = sorted({w for p in (-1,1) for v in vectors.get((y,p),()) for w in v})
        relabel = {w:rename_word(su,w,*permutation) for w in words}
        for w,(sign,t) in relabel.items():
            if rename_word(su,t,*inverse) != (sign,w):
                raise ArithmeticError("The signed trace relabelling did not invert")
        target = sorted(t for _,t in relabel.values())
        lookup = {w:i for i,w in enumerate(target)}
        if len(lookup) != len(words):
            raise ArithmeticError("Relabelling identified distinct stable traces")
        sectors = []
        for p in (-1,1):
            columns = vectors.get((y,p), ())
            entries = []
            for j,v in enumerate(columns):
                scale = lcm(*(int(c.denominator) for c in v.values()))
                for w,c in v.items():
                    sign,t = relabel[w]
                    entries.append((lookup[t],j,str(sign*int(scale*c))))
            sectors.append(dict(parity=p, cohomology=len(columns), fortuitous_quotient=0,
                                class_representatives=dict(shape=[len(target),len(columns)],entries=sorted(entries))))
        rows.append(dict(length=y, words=target, sectors=sectors))
    return rows


def restore(repository, data, n, base, destination):
    su = native(repository)
    archive = data / f"su{n}-level18.zip"
    lower = data / f"su{n}-through16.zip"
    extension = data / f"su{n}-level17.zip"
    receipt = json.loads((data / f"su{n}-level18-review.json").read_bytes())
    base_digest = sha256(base.read_bytes()).hexdigest()
    archive_digest = sha256(archive.read_bytes()).hexdigest()
    with ZipFile(extension) as delta:
        if base_digest != json.loads(delta.read("extension.json"))["full_sha256"]:
            raise ValueError("The complete level-17 parent archive differs")
    if (receipt["colours"], receipt["level"], receipt["archive_sha256"],
            receipt["fortuitous"], receipt["cohomology"]) != (n,18,archive_digest,0,receipt["permanent"]):
        raise ValueError("The signed transport requires the reviewed finite, stable and permanent bases")
    seen = set()
    counts = Counter()
    with output_archive(destination) as tmp, ZipFile(archive) as frozen, ZipFile(base) as parents:
        manifest = json.loads(frozen.read("level.json"))
        if manifest["base_sha256"] != sha256(lower.read_bytes()).hexdigest():
            raise ValueError("The reconstructed dressings have a different level-16 parent archive")
        with ZipFile(tmp, "w") as out:
            for member in sorted(level_members(n,17,0)):
                out.writestr(parents.getinfo(member),parents.read(member),compress_type=ZIP_DEFLATED,compresslevel=7)
            for entry in manifest["representatives"]:
                record = json.loads(frozen.read(entry["member"]))
                w = tuple(record["weight"])
                vectors = basis(su,data,n,record)
                dimension = sum(map(len,vectors.values()))
                if dimension != entry["dimensions"]["cohomology"]:
                    raise ArithmeticError("The level-18 multiplicity changed")
                for raw in entry["orbit"]:
                    v = tuple(raw)
                    permutation = next(p for p in PERMUTATIONS if rename_weight(w,*p)==v)
                    member = name(n,v)
                    if member in seen:
                        raise ValueError("The ordinary charge occurs in two level-18 orbits")
                    seen.add(member)
                    save(out,member,dict(weight=v,colours=n,rows=transported(su,vectors,permutation)))
                    counts.update(charges=1,cohomology=dimension)
            if seen != level_members(n,18,18) or counts["cohomology"] != receipt["permanent"]:
                raise ArithmeticError("The reconstructed ordinary parent basis is incomplete")
            save(out,"representative-inputs.json",dict(colours=n, level=18, base_sha256=base_digest,
                 orbit_archive_sha256=archive_digest, **counts))
    return dict(counts)


def verify(repository, data, n, destination):
    """Check every parent trace against the published files and the signed orbit maps."""
    su = native(repository)
    archive = data / f"su{n}-level18.zip"
    minors = data / f"su{n}-level18-cartan.json.gz"
    reviewed = json.loads((data / f"su{n}-level18-review.json").read_bytes())
    archive_digest = sha256(archive.read_bytes()).hexdigest()
    if (archive_digest,sha256(minors.read_bytes()).hexdigest()) != (reviewed["archive_sha256"],reviewed["cartan_sha256"]):
        raise ArithmeticError("The earlier native minors differ from their independent review")
    witnesses = json.loads(gzip.decompress(minors.read_bytes()))
    counts = Counter()
    through16 = data / f"su{n}-through16.zip"
    level17 = data / f"su{n}-level17.zip"
    with (ZipFile(archive) as frozen, ZipFile(destination) as restored,
          ZipFile(through16) as earlier, ZipFile(level17) as increment):
        expected_members = level_members(n,18,0) | {"representative-inputs.json"}
        if (restored.testzip() or set(restored.namelist()) != expected_members
                or len(restored.namelist()) != len(expected_members)):
            raise ValueError("Corrupt or duplicated representative member")
        for parents, names in ((earlier, level_members(n,16,0)), (increment, level_members(n,17,17))):
            for member in names:
                if parents.read(member) != restored.read(member):
                    raise ArithmeticError("A lower-level trace representative differs")
        scope = json.loads(restored.read("representative-inputs.json"))
        if (scope["colours"] != n or scope["level"] != 18 or scope["orbit_archive_sha256"] != archive_digest
                or scope["base_sha256"] != json.loads(increment.read("extension.json"))["full_sha256"]):
            raise ValueError("The representatives belong to a different level-18 archive")
        seen = set()
        for entry in json.loads(frozen.read("level.json"))["representatives"]:
            member = entry["member"]
            original = json.loads(frozen.read(member))
            w = tuple(original["weight"])
            packet = json.loads(restored.read(name(n,w)))
            if member in witnesses:
                cert = witnesses.pop(member)
            else:
                rows = [dict(row,cartan=row["cartan_lower"]) for row in original["nonzero_sectors"]]
                cert = dict(colours=n,weight=w,rows=rows)
            ranks = reviewed_cartan(n,w,packet,cert)
            if sum(ranks.values()) != entry["dimensions"]["cohomology"]:
                raise ArithmeticError("The transported determinants miss a source class")
            vectors = classes(packet)
            for raw in entry["orbit"]:
                v = tuple(raw)
                target = json.loads(restored.read(name(n,v)))
                action = next(p for p in PERMUTATIONS if rename_weight(w,*p) == v)
                if (v in seen or tuple(target["weight"]) != v or target["colours"] != n
                        or target["rows"] != json.loads(json.dumps(transported(su,vectors,action)))):
                    raise ArithmeticError("A transported trace column differs or occurs twice")
                seen.add(v)
            counts.update(determinants=len(ranks), charges=len(entry["orbit"]),
                          cohomology=len(entry["orbit"])*sum(ranks.values()))
        if (witnesses or {name(n,v) for v in seen} != level_members(n,18,18)
                or counts["charges"]!=scope["charges"] or counts["cohomology"]!=reviewed["permanent"]):
            raise ArithmeticError("Incomplete level-18 representative readback")
    return dict(colours=n, through=18, through17_sha256=scope["base_sha256"],
                representative_sha256=sha256(destination.read_bytes()).hexdigest(),
                input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (
                    through16,level17,archive,minors,data/f"su{n}-level18-review.json")}, **counts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--colours",type=int,choices=(3,4),required=True)
    parser.add_argument("--base",type=Path)
    parser.add_argument("--receipt",type=Path,help="Save the signed-transport and determinant review")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args = parser.parse_args()
    if args.verify:
        result = verify(args.repository.resolve(),args.data,args.colours,args.verify)
        if args.receipt:
            args.receipt.write_text(json.dumps(result,separators=(",",":"))+"\n")
    else:
        if args.base is None or args.receipt:
            parser.error("--out requires --base and --receipt belongs to --verify")
        result = restore(args.repository.resolve(),args.data,args.colours,args.base,args.out)
    print(result,flush=True)
