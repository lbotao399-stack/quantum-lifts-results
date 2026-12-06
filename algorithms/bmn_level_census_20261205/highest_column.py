"""Assemble and replay adjacent native highest-weight minors at level 30."""
import argparse
import json
from pathlib import Path
from zipfile import ZipFile

from spin_six import checked_rows


def cartan_product_rank(product, group, weight, spin):
    count = len(product["witnesses"])
    if (tuple(product["weight"]) != weight or product["group"] != group or product["spin"] != spin
            or not count == product["rank"] == len(product["monomials"])
            or product["prime"] != 1000003 or not 0 < product["determinant"] < product["prime"]
            or len({tuple(m) for m in product["monomials"]}) != count
            or len(product["literal_trace_words"]) != count or not all(product["literal_trace_words"])):
        raise ArithmeticError(("Inconsistent proper-product minor", group, weight, spin))
    return count


def check_native_product(native, group, weight, spin, incoming, determinant):
    count = len(native["witnesses"])
    if (native["group"] != group or tuple(native["weight"]) != weight or native["spin"] != spin
            or native["prime"] != 251 or native["incoming_rank"] != incoming
            or native["boundary_determinant"] != determinant or not 0 < native["determinant"] < 251
            or count != native["product_rank"] or len(set(native["extra_columns"])) != count
            or len(native["extra_columns"]) != count or len(native["literal_trace_words"]) != count
            or not all(native["literal_trace_words"])):
        raise ArithmeticError(("Inconsistent native proper-product quotient", group, weight, spin))
    return count


def native_product_bounds(data, group, six):
    packets = {}
    for path in sorted(data.glob(f"native-products-{group}-*.json")):
        native = json.loads(path.read_bytes())
        w = tuple(native["weight"])
        if w not in six or w in packets or path.stem != "native-products-"+group+"-"+"-".join(map(str,w)):
            raise ArithmeticError(("Inconsistent native product weight", group, w))
        check_native_product(native, group, w, 5, six[w]["outgoing_lower"], six[w]["determinant"])
        packets[w] = native
    return packets


def sixth_boundaries(data, group, characters):
    flavours = json.loads((data/"spin-seven-flavours.json").read_bytes())
    irrep, = (r for r in flavours if r["group"] == group)
    seven = {tuple(c["weight"]): c["highest"] for c in irrep["columns"]}
    with ZipFile(data/"spin-six.zip") as archive:
        return checked_rows(archive, group, characters, seven)


def paired_review(repository, libraries, packet, dimension, incoming):
    from paired_sources import review

    receipt = review(repository, libraries, packet)
    upper = dimension - incoming - receipt["outgoing_lower"]
    if upper < 0:
        raise ArithmeticError("The adjacent native ranks exceed the cochain dimension")
    return dict(receipt, dimension=dimension, incoming_lower=incoming, cohomology_upper=upper)


def discover_five(repository, libraries, data, group, weight, limit, batch, prior=None,
                  cache_bytes=0, cache_directory=None, screen_layouts=False):
    from compressed_images import setup
    from first_spin import highest_column
    from highest_product_minor import run as cartan_products
    from paired_sources import discover_bordered

    with ZipFile(data/(group+".zip")) as archive:
        characters = json.loads(archive.read("characters.json"))
    column = highest_column(characters, group, weight)
    six = sixth_boundaries(data, group, characters)
    incoming = six[weight]["outgoing_lower"]
    lower = cartan_products(repository, group, weight, 5, 16)
    native = native_product_bounds(data, group, six)
    native_rank = native[weight]["product_rank"] if weight in native else 0
    dimension = column["blocks"][5]["dimension"]
    target = dimension - incoming - max(lower["rank"], native_rank)
    boundary = discover_bordered(group, column, 5, target, limit, batch, setup(repository),
                                 libraries, prior, cache_bytes=cache_bytes, cache_directory=cache_directory,
                                 screen_layouts=screen_layouts)
    return boundary, dimension, incoming, lower


def checked(archive, group, characters, six, native=None):
    names = archive.namelist()
    scope = json.loads(archive.read("scope.json"))
    w, lowest = tuple(scope["weight"]), scope["lowest_spin"]
    if (scope["group"] != group or scope["level"] != 30 or len(names) != len(set(names))
            or not 1 <= lowest <= 5 or w not in six or six[w]["cohomology_upper"] != 0):
        raise ValueError("Incomplete highest-weight scope or upper boundary")
    column, = (c for c in characters["columns"] if tuple(c["weight"]) == w)
    dims = [b["dimension"] for b in column["blocks"]]
    incoming = six[w]["outgoing_lower"]
    expected = {"scope.json"}
    result = {}
    for spin in range(5, lowest-1, -1):
        if spin == 1:
            outgoing = dims[0]
        else:
            b, r = f"{spin}/boundary.json", f"{spin}/review.json"
            expected.update((b, r))
            packet, literal = (json.loads(archive.read(n)) for n in (b, r))
            outgoing = len(packet["witnesses"])
            cols = packet["evaluation_columns"]
            if (packet["level"] != 30 or packet["group"] != group or packet["spin"] != spin
                    or tuple(packet["highest_weight"]) != w or packet["prime"] != 251
                    or any(packet[k] != literal[k] for k in ("group","spin","highest_weight","prime","determinant"))
                    or not 0 < packet["determinant"] < 251 or len(set(cols)) != len(cols)
                    or len(cols) != outgoing or any(not 0 <= i < packet["width"] for i in cols)
                    or not outgoing == packet["rank_lower"] == literal["outgoing_lower"]
                    or literal["incoming_lower"] != incoming or literal["dimension"] != dims[spin]
                    or literal["cohomology_upper"] != dims[spin]-incoming-outgoing
                    or literal["joint_coordinates"] != outgoing*packet["width"]
                    or literal["nilpotence_checks"] != outgoing
                    or literal["root_equations"] != outgoing*(4 if w == (5,5,5) else 2)):
                raise ArithmeticError(("Inconsistent highest-weight boundary certificate", group, w, spin))
        upper = dims[spin]-incoming-outgoing
        lower = 0
        name = f"{spin}/products.json"
        if name in names:
            expected.add(name)
            product = json.loads(archive.read(name))
            lower = cartan_product_rank(product, group, w, spin)
        if spin == 5 and native and w in native:
            lower = max(lower, native[w]["product_rank"])
        if lower > upper:
            raise ArithmeticError(("Cohomology bounds cross", group, w, spin))
        result[spin] = dict(incoming=incoming, outgoing=outgoing, lower=lower, upper=upper)
        incoming = outgoing
    if expected != set(names):
        raise ValueError("Unexpected entries in the highest-weight archive")
    return w, result


def replay(repository, libraries, data, archive_path):
    from highest_product_minor import run as products
    from singlet_images import review, run

    with ZipFile(archive_path) as archive:
        scope = json.loads(archive.read("scope.json"))
        group, w = scope["group"], tuple(scope["weight"])
        with ZipFile(data/f"{group}.zip") as source:
            chars = json.loads(source.read("characters.json"))
        six = sixth_boundaries(data, group, chars)
        native = native_product_bounds(data, group, six)
        _, bounds = checked(archive, group, chars, six, native)
        previous = six[w]
        for spin in sorted(bounds, reverse=True):
            if spin >= 2:
                packet = json.loads(archive.read(f"{spin}/boundary.json"))
                receipt = json.loads(archive.read(f"{spin}/review.json"))
                if packet.get("construction") == "paired_flavour_slots":
                    column, = (c for c in chars["columns"] if tuple(c["weight"]) == w)
                    previous = paired_review(repository, libraries, packet, column["blocks"][spin]["dimension"],
                                             previous["outgoing_lower"])
                else:
                    construction = w if packet.get("construction") == "highest_tensor_product" else None
                    fresh = run(repository,libraries,data,group,spin,packet["width"],packet["seed"],
                                construction,packet.get("source_factor"),packet.get("shared_traces",False))
                    if json.loads(json.dumps(fresh)) != packet:
                        raise ArithmeticError(("Reconstructed boundary differs", group, w, spin))
                    previous = review(repository,libraries,data,packet,previous,
                                      shared_traces=receipt.get("shared_trace_review",False))
                if previous != receipt:
                    raise ArithmeticError(("Reconstructed variation differs", group, w, spin))
            name = f"{spin}/products.json"
            if name in archive.namelist():
                actual = products(repository,group,w,spin,scope["product_points"])
                if json.loads(json.dumps(actual)) != json.loads(archive.read(name)):
                    raise ArithmeticError(("Reconstructed integral products differ", group, w, spin))
            if spin == 5 and w in native:
                from native_highest_products import calculate
                calculate(repository, libraries, data, group, w, native[w])
        return bounds


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repository", "libraries", "archive"):
        p.add_argument("--"+name, required=True, type=Path)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    a = p.parse_args()
    print(replay(a.repository.resolve(),a.libraries.resolve(),a.data.resolve(),a.archive))
