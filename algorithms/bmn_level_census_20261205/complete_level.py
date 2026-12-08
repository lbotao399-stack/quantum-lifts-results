"""Recover every boundary rank and Cartan multiplicity in a completed level-30 census."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from characters import generate
from flavour_spectrum import calculate as spectrum
from level_coverage import coverage
from product_index import product_ranks


def read(path):
    return json.loads(path.read_bytes())


def certify(repository, data, group):
    level = 30
    characters = generate(group, level)
    with ZipFile(data / f"{group}.zip") as source:
        if json.loads(json.dumps(characters)) != json.loads(source.read("characters.json")):
            raise ArithmeticError("The character generated from the seven letters differs")
    native = repository / "algorithms/bmn_rank_certificates_20261117/evidence/inputs"
    filename = {"Sp3": "sp3_parity_index_j30_j32_v1.json", "G2": "g2_parity_index_j28_j30_v1.json"}[group]
    reference, = (r for r in read(native / filename)["levels"] if r["level"] == level)
    earlier = {tuple(c["weights"]): c for c in reference["columns"]}
    ledger = coverage(repository, data, group)
    saved, = (r for r in read(data / "level-coverage.json") if r["group"] == group)
    if ledger["open"] or json.loads(json.dumps(ledger)) != saved:
        raise ArithmeticError("The independently reviewed census still has an open or changed block")
    cohomology = {(tuple(b["weight"]), b["spin"]): b for b in ledger["blocks"]}
    flavour = spectrum(repository, data, group)
    if json.loads(json.dumps(flavour)) != read(data / f"flavour-spectrum-{group}.json"):
        raise ArithmeticError("The ordinary weight character differs from the certified spectrum")
    images = product_ranks(data, group)
    restriction_file = data / f"restriction-{group}.json"
    restriction = read(restriction_file)
    if (restriction["group"], restriction["level"]) != (group, level):
        raise ValueError("The colour restriction belongs to a different group or level")
    restricted = {}
    for spin_row in restriction["rows"]:
        for entry in spin_row["blocks"]:
            key = tuple(entry["weight"]), spin_row["spin"]
            if key in restricted:
                raise ValueError("Repeated weight and spin in the colour restriction")
            restricted[key] = entry["source"], entry["target"], entry["rank"]
    ambient = {r["spin"]: {tuple(w): n for w, n in r["highest"]}
               for r in read(data / f"cartan-character-{group}.json")["rows"]}
    index, = (r for r in read(data / "product-index.json") if r["group"] == group)
    indices = {tuple(b["weight"]): b for b in index["blocks"]}
    columns = []
    spin_totals = {}
    nonempty = nonzero = 0
    highest_cochains = highest_boundaries = highest_cohomology = 0
    for column in characters["columns"]:
        weight = tuple(column["weight"])
        first, second, third = weight
        dimension = (first - second + 1) * (second - third + 1) * (first - third + 2) // 2
        comparison = {r["sector"][0]: r for r in earlier[weight]["sectors"]}
        ranks = []
        outgoing = 0
        signed = cartan_rank = 0
        for s, block in enumerate(column["blocks"]):
            native_block = comparison[s]
            h = cohomology[weight, s]
            size, classes = block["dimension"], h["cohomology"]
            if (s != block["spin"] or (size, block["by_fermions"]) !=
                    (native_block["dimension"], native_block["by_fermions"]) or h["cochains"] != size):
                raise ArithmeticError(("The independent unsigned character differs", group, weight, s))
            if not h["certificates"] or h["proper_product_quotient"] != 0 or h["fortuitous_quotient"] != 0:
                raise ArithmeticError(("Incomplete native product or boundary certificate", group, weight, s))
            incoming = size - outgoing - classes
            rank = images.get(s, {}).get(weight, 0)
            target = ambient[s].get(weight, 0)
            if (classes, target, rank) != restricted.pop((weight, s), (0, 0, 0)):
                raise ArithmeticError(("The independent colour restriction differs", group, weight, s))
            if incoming < 0 or not 0 <= rank <= min(classes, target):
                raise ArithmeticError(("Impossible rational rank", group, weight, s))
            row = dict(spin=s, cochains=size, outgoing=outgoing, incoming=incoming, cohomology=classes,
                       proper_products=classes, cartan_rank=rank, kernel=classes-rank, cokernel=target-rank)
            counts = spin_totals.setdefault(s, Counter())
            counts.update({key: dimension * value for key, value in row.items() if key != "spin"})
            ranks.append(row)
            highest_cochains += size
            highest_cohomology += classes
            highest_boundaries += outgoing
            signed += (-1)**block["length"] * classes
            nonempty += int(size > 0)
            nonzero += int(classes > 0)
            cartan_rank += rank
            outgoing = incoming
        if outgoing or signed != earlier[weight]["even_minus_odd_length_index"]:
            raise ArithmeticError(("Terminal rank or independent index differs", group, weight))
        if (dimension, signed, cartan_rank) != tuple(indices[weight][k] for k in
                ("flavour_dimension", "native_index", "product_rank")):
            raise ArithmeticError(("The prior index or Cartan image differs", group, weight))
        columns.append(dict(weight=weight, flavour_dimension=dimension, ranks=ranks))
    weights = {tuple(c["weight"]) for c in columns}
    expected = {(i, j, 15-i-j) for i in range(16) for j in range(i+1) if j >= 15-i-j >= 0}
    if weights != expected or set(earlier) != expected or len(columns) != len(expected):
        raise ValueError("Missing or repeated highest weight")
    if restricted or nonempty != ledger["nonempty"] or highest_cochains != 2*highest_boundaries + highest_cohomology:
        raise ArithmeticError("Highest-weight rank-nullity failed")
    physical = {r["spin"]: sum(r["ordinary"]) for r in flavour["complete_rows"]}
    if {s: counts["cohomology"] for s, counts in spin_totals.items()} != physical:
        raise ArithmeticError("The Weyl dimension sum differs from the ordinary-weight decomposition")
    total = sum(spin_totals.values(), Counter())
    if (total["outgoing"] != total["incoming"] or total["cochains"] != 2*total["outgoing"] + total["cohomology"]
            or total["cohomology"] != total["cartan_rank"] + total["kernel"]):
        raise ArithmeticError("Full-flavour rank-nullity failed")
    return dict(group=group, level=level, nonempty_blocks=nonempty, nonzero_cohomology_blocks=nonzero,
                highest_cochains=highest_cochains, highest_boundary_rank_sum=highest_boundaries,
                highest_cohomology=highest_cohomology, fortuitous_quotient=0, proper_product_quotient=0,
                native_character_sha256=sha256((native / filename).read_bytes()).hexdigest(),
                restriction_sha256=sha256(restriction_file.read_bytes()).hexdigest(),
                totals=total, by_spin=spin_totals, columns=columns)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", required=True, type=Path)
    parser.add_argument("--group", required=True, choices=("Sp3", "G2"))
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = certify(args.repository.resolve(), args.data.resolve(), args.group)
    encoded = (json.dumps(result, separators=(",", ":")) + "\n").encode()
    if args.out:
        args.out.write_bytes(encoded)
    elif args.verify.read_bytes() != encoded:
        raise ArithmeticError("The full-level rank certificate differs")
    print(result["group"], result["nonempty_blocks"], result["nonzero_cohomology_blocks"], dict(result["totals"]))
