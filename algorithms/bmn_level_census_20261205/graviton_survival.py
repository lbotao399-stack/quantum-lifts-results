"""Count level-30 BMN classes with a multi-graviton completion and no incoming charge."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

from compressed_images import setup
from flavour_spectrum import flavour_weights
from level_coverage import coverage


def native_factors(repository):
    setup(repository)
    from fortuity.bmn.words import Q_expr, graviton_generators
    from protected import graph_expr
    from sp_direct_hw_cartan_products_v1 import generators

    expected = {}
    for name, expression in graviton_generators(6, 1):
        graph = graph_expr(expression)
        if graph:
            if Q_expr(expression) or name[0] not in ("u", "v", "w") or name[1] not in (2, 4, 6) or name in expected:
                raise ArithmeticError("Invalid single-graviton component")
            expected[name] = graph
    actual = generators(251)
    if len(actual) != len(expected) or {g["name"]: g["expr"] for g in actual} != expected:
        raise ArithmeticError("The native product catalogue differs from the graviton components")
    return dict(sorted(Counter(name[0] for name in expected).items()))


def two_flavours(data, group):
    with ZipFile(data / f"{group}.zip") as z:
        table = json.loads(z.read("cartan.json"))
    checked = 0
    for row in table["blocks"]:
        if len(row["witnesses"]) != row["proper_rank"] or row["proper_rank"] != row["cartan_dimension"]:
            raise ArithmeticError("The two-flavour product witnesses are incomplete")
        for recipe in row["witnesses"]:
            if len(recipe) < 2 or any(d not in (2, 4, 6) or f not in (0, 1) or not 0 <= t <= d-f
                                      for d, t, f in recipe):
                raise ValueError("Unknown polarized trace component")
            if tuple(map(sum, zip(*[(d-t, t+f, f) for d, t, f in recipe], strict=True))) != (
                    15-row["b"], row["b"], row["spin"]):
                raise ArithmeticError("Incorrect native flavour or spin of a product")
            checked += 1
    return checked


def calculate(repository, data):
    factors = native_factors(repository)
    path = data / "level-coverage.json"
    census = json.loads(path.read_bytes())
    product_table = data / "product-character-Sp3-3.json"
    products = json.loads(product_table.read_bytes())
    if (products["group"], products["spin"], products["level"]) != ("Sp3", 3, 30):
        raise ValueError("Wrong symplectic proper-product character")
    lower = {tuple(w): h for w, h in products["highest"]}
    if len(lower) != 27:
        raise ValueError("The Cartan product character omits a dominant flavour weight")
    result = []
    for group in ("G2", "Sp3"):
        row, = (r for r in census if r["group"] == group)
        if row != json.loads(json.dumps(coverage(repository, data, group))):
            raise ArithmeticError("The saved level census has changed")
        spins = Counter()
        open_sectors = []
        resolved_dimension = 0
        for block in row["blocks"]:
            w, spin = tuple(block["weight"]), block["spin"]
            d = sum(flavour_weights(w).values())
            cartan = lower[w] if group == "Sp3" and spin == 3 else 0
            h = block["cohomology"]
            if h is None:
                open_sectors.append(dict(weight=w, spin=spin, permanent_lower=cartan))
                spins[spin] += d*cartan
            else:
                if (h < cartan or block["proper_product_quotient"] != 0
                        or block["fortuitous_quotient"] != 0):
                    raise ArithmeticError("A resolved block lacks a spanning proper-product certificate")
                spins[spin] += d*h
                resolved_dimension += d*h
        if len(open_sectors) != row["open"]:
            raise ValueError("The native census and open-sector list differ")
        result.append(dict(group=group, level=30, nonempty=row["nonempty"], solved=row["solved"],
                           two_flavour_product_witnesses=two_flavours(data, group),
                           resolved_dimension=resolved_dimension, permanent_lower=spins.total(),
                           by_spin=dict(sorted(spins.items())), open_sectors=open_sectors))
    return dict(single_graviton_components=factors, coverage_sha256=sha256(path.read_bytes()).hexdigest(),
                symplectic_product_sha256=sha256(product_table.read_bytes()).hexdigest(), groups=result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    a = p.parse_args()
    value = calculate(a.repository.resolve(), a.data)
    raw = (json.dumps(value, indent=2) + "\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes() != raw:
        raise ArithmeticError("The permanent-class census differs")
    for row in value["groups"]:
        print(row["group"], row["resolved_dimension"], row["permanent_lower"])
