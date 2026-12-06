"""Reconstruct the complete G2 level-22 cohomology and its colour Cartan restriction."""
import argparse
from collections import Counter, defaultdict
from itertools import permutations
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from cartan_kernel import calculate as cartan_kernel
from characters import generate
from ordinary_product_image import calculate as joint_products
from review_three import review
from spin_seven import highest_weights
from three_flavours import solve


def encode(x):
    return (json.dumps(x, separators=(",", ":")) + "\n").encode()


def calculate(repository, libraries, folder):
    folder.mkdir(parents=True, exist_ok=False)
    chars = generate("G2", 22)
    weights = [tuple(c["weight"]) for c in chars["columns"]]
    records = {"characters.json": encode(chars)}
    ordinary = defaultdict(Counter)
    kernels = defaultdict(Counter)
    rows = []
    for w in weights:
        tag = "-".join(map(str, w))
        solve(repository, libraries, chars, w, 72, folder)
        raw = (folder / (tag + ".json")).read_bytes()
        column = json.loads(raw)
        checked = review(column, repository, libraries)
        records[tag+"/column.json"] = raw
        records[tag+"/review.json"] = encode(checked)
        h = checked["cohomology_upper"]
        restriction = checked["proper_lower"].copy()
        for spin, (lower, upper) in enumerate(zip(checked["proper_lower"], h)):
            if lower < upper:
                products, literal = joint_products(repository, libraries, column, checked, spin)
                if not literal["saturated"]:
                    raise ArithmeticError(("The full proper-product quotient remains open", w, spin))
                kernel = cartan_kernel(repository, json.loads(encode(products)), literal)
                if not lower <= kernel["cartan_rank"] <= upper:
                    raise ArithmeticError("The integral restriction contradicts the Cartan minor")
                for name, value in (("products", products), ("literal", literal), ("kernel", kernel)):
                    records[f"{tag}/{spin}-{name}.json"] = encode(value)
                restriction[spin] = kernel["cartan_rank"]
            for permuted in set(permutations(w)):
                ordinary[spin][permuted] = upper
                kernels[spin][permuted] = upper-restriction[spin]
        rows.append(dict(weight=w, cohomology=h, restriction_rank=restriction))
    character = []
    for spin in sorted(ordinary):
        cohomology = highest_weights(ordinary[spin], weights)
        kernel = highest_weights(kernels[spin], weights)
        character.append(dict(spin=spin, dimension=sum(ordinary[spin].values()),
                              kernel_dimension=sum(kernels[spin].values()),
                              highest=[[w, cohomology[w], kernel[w]] for w in weights if cohomology[w]]))
    result = dict(group="G2", level=22, columns=rows, character=character,
                  verified_boundary_entries=sum(json.loads(v)["verified_entries"] for k,v in records.items()
                                                if k.endswith("/review.json")))
    records["spectrum.json"] = encode(result)
    return records, result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repository", "libraries", "scratch", "archive"):
        p.add_argument("--"+name, type=Path, required=True)
    p.add_argument("--write", action="store_true", help="Create a new archive instead of checking one")
    a = p.parse_args()
    records, result = calculate(a.repository.resolve(), a.libraries.resolve(), a.scratch.resolve())
    if a.write:
        with ZipFile(a.archive, "x") as archive:
            for name, data in sorted(records.items()):
                entry = ZipInfo(name, (2026, 12, 6, 0, 0, 0))
                entry.external_attr = 0o100644 << 16
                archive.writestr(entry, data, compress_type=ZIP_DEFLATED, compresslevel=9)
    with ZipFile(a.archive) as archive:
        if sorted(archive.namelist()) != sorted(records) or any(archive.read(k) != v for k,v in records.items()):
            raise ArithmeticError("The reconstructed scientific archive differs")
    print([(r["spin"], r["dimension"], r["kernel_dimension"]) for r in result["character"]])
