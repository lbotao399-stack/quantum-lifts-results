"""Certify adjacent level-30 cohomology ranks with integral spin-three and spin-four sources."""
import argparse
import json
from pathlib import Path
from zipfile import ZipFile

from first_spin import highest_column
from highest_column import cartan_product_rank, check_native_product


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
    for name in ("3/native-products.json", "3/cartan-products.json"):
        if name not in names:
            continue
        if products is not None:
            raise ValueError("Supply one decisive spin-three product certificate")
        if name == "3/native-products.json" and 4 not in ranks:
            raise ValueError("The spin-three product requires its native spin-four frame")
        products = json.loads(archive.read(name))
        if ("incoming_rank" in products) != (name == "3/native-products.json"):
            raise ValueError("The spin-three product has the wrong certificate type")
        expected.add(name)
    if expected != set(names):
        raise ValueError("Unexpected middle-spin archive entry")
    return scope, ranks, products


def boundary_rank(group, weight, spin, p, r):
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
    return size


def checked(archive, group, characters, adjacent):
    scope, packets, products = read(archive)
    weight = tuple(scope["weight"])
    column = highest_column(characters, group, weight)
    if scope["group"] != group or scope["level"] != 30:
        raise ValueError("Inconsistent middle-spin scope")
    dims = {b["spin"]: b["dimension"] for b in column["blocks"]}
    ranks = dict(adjacent)
    for spin, (p, r) in packets.items():
        size = boundary_rank(group, weight, spin, p, r)
        ranks[spin] = max(size, ranks.get(spin, 0))
    lower = 0
    if products is not None and "incoming_rank" not in products:
        lower = cartan_product_rank(products, group, weight, 3)
    elif products is not None:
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
        if spin == 4 and products is not None and "incoming_rank" in products:
            products_on_frame(scope["group"], tuple(scope["weight"]), 3, packet, frame,
                              setup(repository), libraries, products)
        print(scope["group"], scope["weight"], spin, actual["outgoing_lower"], actual["determinant"], flush=True)
        del frame
    if products is not None and "incoming_rank" not in products:
        from highest_product_minor import run
        actual = run(repository, scope["group"], tuple(scope["weight"]), 3, 16)
        if json.loads(json.dumps(actual)) != products:
            raise ArithmeticError("The integral Cartan product minor differs")


def fourth_search_bounds(repository, data, group, column, characters):
    from highest_column import native_product_bounds, sixth_boundaries
    from highest_product_minor import run as cartan_products

    weight = tuple(column["weight"])
    tag = group + "-" + "-".join(map(str, weight))
    with ZipFile(data / ("middle-" + tag + ".zip")) as archive:
        scope, packets, _ = read(archive)
    if (scope["group"], scope["level"], tuple(scope["weight"])) != (group, 30, weight):
        raise ValueError("The spin-three boundary belongs to a different column")
    third = boundary_rank(group, weight, 3, *packets[3])
    lower_third = cartan_products(repository, group, weight, 3, 16)["rank"]
    dims = [block["dimension"] for block in column["blocks"]]
    upper = dims[3] - third - lower_third
    six = sixth_boundaries(data, group, characters)
    products = native_product_bounds(data, group, six)
    fifth_products = products[weight]["product_rank"] if weight in products else 0
    fifth_upper = dims[5] - six[weight]["outgoing_lower"] - fifth_products
    # Reaching this sampling goal can close spin four once the fifth rank is verified.
    # A missed goal or positive middle cohomology does not invalidate the native minor.
    goal = min(upper, max(0, dims[4] - fifth_upper))
    return upper, goal


def discover(repository, libraries, data, group, weight, spin, limit, batch, prior=None,
             extra_columns=48, from_third=False, cache_bytes=0, cache_directory=None, screen_layouts=False):
    from compressed_images import setup
    from first_spin import checked as first
    from highest_column import checked as upper_column, native_product_bounds
    from paired_sources import discover_bordered
    from spin_six import checked_rows

    tag = group+"-"+"-".join(map(str, weight))
    with ZipFile(data/(group+".zip")) as counts:
        characters = json.loads(counts.read("characters.json"))
    column = highest_column(characters, group, weight)
    if from_third:
        if spin != 4:
            raise ValueError("A spin-three certificate bounds an incoming spin-four image")
        upper, goal = fourth_search_bounds(repository, data, group, column, characters)
        return discover_bordered(group, column, spin, upper, limit, batch, setup(repository), libraries,
                                 prior, extra_columns, stop_rank=goal, cache_bytes=cache_bytes,
                                 cache_directory=cache_directory, screen_layouts=screen_layouts)
    if spin == 3:
        with ZipFile(data/("first-spin-"+tag+".zip")) as archive:
            key, first_spin = first(archive, group, characters)
        cap = column["blocks"][2]["dimension"] - first_spin["incoming_lower"]
    elif spin == 4:
        flavours = json.loads((data/"spin-seven-flavours.json").read_bytes())
        row, = (r for r in flavours if r["group"] == group)
        seven = {tuple(c["weight"]): c["highest"] for c in row["columns"]}
        with ZipFile(data/"spin-six.zip") as archive:
            six = checked_rows(archive, group, characters, seven)
        with ZipFile(data/("highest-"+tag+".zip")) as archive:
            key, previous = upper_column(archive, group, characters, six, native_product_bounds(data, group, six))
        cap = column["blocks"][4]["dimension"] - previous[5]["outgoing"]
    else:
        raise ValueError("Expected a spin-three or spin-four source")
    if key != weight:
        raise ValueError("Adjacent boundary has the wrong highest weight")
    return discover_bordered(group, column, spin, cap, limit, batch, setup(repository), libraries,
                             prior, extra_columns, cache_bytes=cache_bytes, cache_directory=cache_directory,
                             screen_layouts=screen_layouts)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--libraries", type=Path, required=True)
    p.add_argument("archive", nargs="?", type=Path)
    p.add_argument("--discover", type=int, choices=(3,4), metavar="SPIN")
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--group", choices=("G2","Sp3"))
    p.add_argument("--weight", type=int, nargs=3)
    p.add_argument("--limit", type=int, default=30000)
    p.add_argument("--batch", type=int, default=768)
    p.add_argument("--extra-columns", type=int, default=48,
                   help="Evaluation columns beyond the boundary rank cap, available for testing products")
    p.add_argument("--resume", type=Path)
    p.add_argument("--screen-layouts", action="store_true", help="Eliminate dependent formal trace sources before evaluation")
    p.add_argument("--from-third", action="store_true",
                   help="Use a verified spin-three boundary while the spin-five search is in progress")
    p.add_argument("--cache-mib", type=int, default=0,
                   help="Disk-backed native word image cache for this search, in MiB")
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    if a.discover:
        if not a.group or a.weight is None or a.out is None or a.archive:
            p.error("discovery requires group, weight and output path")
        prior = json.loads(a.resume.read_bytes()) if a.resume else None
        record = discover(a.repository.resolve(), a.libraries.resolve(), a.data, a.group, tuple(a.weight),
                          a.discover, a.limit, a.batch, prior, a.extra_columns, a.from_third,
                          cache_bytes=a.cache_mib*1024**2, cache_directory=a.out.parent, screen_layouts=a.screen_layouts)
        a.out.write_text(json.dumps(record,separators=(",",":"))+"\n")
    else:
        if a.archive is None:
            p.error("replay requires a boundary archive")
        with ZipFile(a.archive) as stored:
            replay(a.repository.resolve(), a.libraries.resolve(), stored)
