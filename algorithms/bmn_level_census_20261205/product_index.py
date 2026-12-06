"""Compare the complete native level-30 index with the Cartan image of proper products."""
import argparse
from collections import Counter
import json
from pathlib import Path
from zipfile import ZipFile

from flavour_spectrum import flavour_weights
from review_three import weight_multiplicity


def product_ranks(data, group):
    if group == "G2":
        native = json.loads((data / "restriction-G2.json").read_bytes())
        if (native["group"], native["level"]) != (group, 30):
            raise ValueError("Wrong exceptional restriction record")
        return {row["spin"]: {tuple(b["weight"]): b["rank"] for b in row["blocks"]}
                for row in native["rows"]}

    first = json.loads((data / "first-spin-Sp3-image.json").read_bytes())
    seventh = json.loads((data / "restriction-Sp3-7.json").read_bytes())
    ranks = {}
    for spin, record in ((1, first), (7, seventh)):
        if (record["group"], record["level"], record["spin"]) != (group, 30, spin):
            raise ValueError("Wrong symplectic restriction record")
        ranks[spin] = {tuple(b["weight"]): (b["products"]["rank"] if spin == 1 else b["rank"])
                       for b in record["blocks"]}
    for spin in (3, 5):
        record = json.loads((data / f"product-character-Sp3-{spin}.json").read_bytes())
        if (record["group"], record["level"], record["spin"]) != (group, 30, spin):
            raise ValueError("Wrong symplectic product character")
        highest = {tuple(w): n for w, n in record["highest"]}
        for block in record["blocks"]:
            w = tuple(block["weight"])
            if sum(n * weight_multiplicity(v, w) for v, n in highest.items()) != block["rank"]:
                raise ArithmeticError("The highest weights do not reproduce a product minor rank")
        ranks[spin] = highest
    return ranks


def calculate(repository, data, group):
    with ZipFile(data / f"{group}.zip") as archive:
        native = json.loads(archive.read("characters.json"))
    stem = {"Sp3": "sp3_parity_index_j30_j32_v1", "G2": "g2_parity_index_j28_j30_v1"}[group]
    path = repository / "algorithms/bmn_rank_certificates_20261117/evidence/inputs" / (stem + ".json")
    source, = (row for row in json.loads(path.read_bytes())["levels"] if row["level"] == 30)
    checked = {tuple(c["weights"]): c for c in source["columns"]}
    ranks = product_ranks(data, group)
    targets = json.loads((data / f"cartan-character-{group}.json").read_bytes())
    images = {s: sum(n * sum(flavour_weights(w).values()) for w, n in by_weight.items())
              for s, by_weight in ranks.items()}
    # Every commuting monomial has even length by simultaneous colour reversal.
    # The only other odd spin with a Cartan target is nine, with zero native cohomology.
    with ZipFile(data / "balanced.zip") as archive:
        top = json.loads(archive.read(f"{group}/top-review.json"))
    vanishing = {r["spin"] for r in top["rows"] if r["complete"] and r["cohomology_upper"] == 0}
    for row in targets["rows"]:
        spin = row["spin"]
        if (row["dimension"] and spin not in ranks and spin not in vanishing
                or images.get(spin, 0) > row["dimension"]
                or spin % 2 == 0 and (row["dimension"] or images.get(spin, 0))):
            raise ArithmeticError("A possible Cartan product sector is unaccounted for")
    blocks = []
    ordinary = Counter()
    for col in native["columns"]:
        w = tuple(col["weight"])
        source_col = checked[w]
        sizes = {b["spin"]: b["dimension"] for b in col["blocks"]}
        if sizes != {b["sector"][0]: b["dimension"] for b in source_col["sectors"]}:
            raise ArithmeticError("The two native cochain characters differ")
        index = sum((1 if spin % 2 else -1) * size for spin, size in sizes.items())
        if index != source_col["even_minus_odd_length_index"]:
            raise ArithmeticError("The spin and length index conventions disagree")
        restricted = sum(by_weight.get(w, 0) for by_weight in ranks.values())
        excess = index - restricted
        weights = flavour_weights(w)
        blocks.append(dict(weight=list(w), flavour_dimension=sum(weights.values()),
                           native_index=index, product_rank=restricted, difference=excess))
        ordinary.update({v: excess * mult for v, mult in weights.items()})
    if (len(blocks) != 27 or {tuple(b["weight"]) for b in blocks} != set(checked)
            or len(ordinary) != 136):
        raise ArithmeticError("The level-30 weight inventory is incomplete")
    total_index = sum(b["native_index"] * b["flavour_dimension"] for b in blocks)
    total_rank = sum(images.values())
    if sum(ordinary.values()) != total_index - total_rank:
        raise ArithmeticError("The ordinary and highest-weight totals differ")
    if group == "G2":
        restriction = json.loads((data / "restriction-G2.json").read_bytes())
        expected = Counter()
        for row in restriction["rows"]:
            for block in row["blocks"]:
                expected[tuple(block["weight"])] += block["source"] - block["rank"]
        if any(b["difference"] != expected[tuple(b["weight"])] for b in blocks):
            raise ArithmeticError("The complete exceptional native kernel differs")
    return dict(group=group, level=30, native_index=total_index, product_rank=total_rank,
                difference=total_index-total_rank, blocks=blocks)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", required=True, type=Path)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = p.parse_args()
    records = [calculate(args.repository, args.data, g) for g in ("G2", "Sp3")]
    encoded = (json.dumps(records, separators=(",", ":")) + "\n").encode()
    if args.verify:
        if args.verify.read_bytes() != encoded:
            raise ArithmeticError("The native and Cartan index certificate differs")
    else:
        args.out.write_bytes(encoded)
    for row in records:
        print(row["group"], row["native_index"], row["product_rank"], row["difference"])
