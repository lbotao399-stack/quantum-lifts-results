"""Certify adjacent level-30 cohomology ranks with integral spin-three and spin-four sources."""
import argparse
import json
from pathlib import Path
from zipfile import ZipFile

from first_spin import highest_column
from highest_column import check_native_product


def read(archive):
    names = archive.namelist()
    if len(names) != len(set(names)):
        raise ValueError("Duplicate middle-spin archive entry")
    scope = json.loads(archive.read("scope.json"))
    spins = scope["source_spins"]
    if not spins or spins != sorted(set(spins)) or set(spins) - {3, 4}:
        raise ValueError("Expected distinct spin-three or spin-four source packets")
    ranks = {s: tuple(json.loads(archive.read(f"{s}/{name}.json")) for name in ("boundary", "review"))
             for s in spins}
    expected = {"scope.json"} | {f"{s}/{n}.json" for s in spins for n in ("boundary", "review")}
    products = None
    if "3/native-products.json" in names:
        if 4 not in ranks:
            raise ValueError("The spin-three product requires its native spin-four frame")
        products = json.loads(archive.read("3/native-products.json"))
        expected.add("3/native-products.json")
    if expected != set(names):
        raise ValueError("Unexpected middle-spin archive entry")
    return scope, ranks, products


def checked(archive, group, characters, adjacent):
    scope, packets, products = read(archive)
    weight = tuple(scope["weight"])
    column = highest_column(characters, group, weight)
    if scope["group"] != group or scope["level"] != 30:
        raise ValueError("Inconsistent middle-spin scope")
    dims = {b["spin"]: b["dimension"] for b in column["blocks"]}
    ranks = dict(adjacent)
    for spin, (p, r) in packets.items():
        size, cols = len(p["witnesses"]), p["evaluation_columns"]
        if ((p["group"], p["level"], tuple(p["highest_weight"]), p["spin"], p["prime"],
             p["construction"]) != (group, 30, weight, spin, 251, "paired_flavour_slots")
                or any(p[k] != r[k] for k in ("group", "highest_weight", "spin", "prime", "determinant"))
                or not 0 < p["determinant"] < 251 or not 0 < size == p["rank_lower"] == r["outgoing_lower"]
                or len(cols) != size or len(set(cols)) != size or any(j < 0 or j >= p["width"] for j in cols)
                or r["joint_coordinates"] != size*p["width"] or r["nilpotence_checks"] != size
                or r["root_equations"] != size*(4 if weight == (5,5,5) else 2)
                or min(r["literal_trace_values"], r["numpy_controls"]) <= 0):
            raise ArithmeticError(("Invalid paired highest-weight boundary", group, weight, spin))
        ranks[spin] = max(size, ranks.get(spin, 0))
    lower = 0
    if products is not None:
        p = packets[4][0]
        if 5 not in ranks or p["rank_lower"] + ranks[5] != dims[4]:
            raise ArithmeticError("The spin-four frame must span the full incoming image")
        lower = check_native_product(products, group, weight, 3, p["rank_lower"], p["determinant"])
        extra = products["extra_columns"]
        if set(extra).intersection(p["evaluation_columns"]) or any(i < 0 or i >= p["width"] for i in extra):
            raise ArithmeticError("The product columns overlap the boundary or leave the frame")
    bounds = {}
    for spin in range(2, 5):
        if (spin not in packets and spin+1 not in packets) or spin not in ranks or spin+1 not in ranks:
            continue
        upper = dims[spin] - ranks[spin] - ranks[spin+1]
        products_at_spin = lower if spin == 3 else 0
        if products_at_spin > upper:
            raise ArithmeticError(("Inconsistent adjacent rank bounds", group, weight, spin))
        bounds[spin] = dict(outgoing=ranks[spin], incoming=ranks[spin+1], lower=products_at_spin, upper=upper)
    return weight, bounds


def replay(repository, libraries, archive):
    from compressed_images import setup
    from native_highest_products import products_on_frame
    from paired_sources import reviewed_frame

    scope, packets, products = read(archive)
    for spin, (packet, receipt) in packets.items():
        actual, frame = reviewed_frame(repository, libraries, packet)
        if actual != receipt:
            raise ArithmeticError("The literal spin boundary differs from its receipt")
        if spin == 4 and products is not None:
            products_on_frame(scope["group"], tuple(scope["weight"]), 3, packet, frame,
                              setup(repository), libraries, products)
        print(scope["group"], scope["weight"], spin, actual["outgoing_lower"], actual["determinant"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--libraries", type=Path, required=True)
    p.add_argument("archive", type=Path)
    a = p.parse_args()
    with ZipFile(a.archive) as stored:
        replay(a.repository.resolve(), a.libraries.resolve(), stored)
