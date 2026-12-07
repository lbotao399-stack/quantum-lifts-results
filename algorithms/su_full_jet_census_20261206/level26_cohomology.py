"""Extract the three-colour level-26 cohomology from adjacent ranks and Taylor multiplicities."""
import argparse
from functools import cache
import json
from pathlib import Path
from zipfile import ZipFile

from bmn_sources import highest_columns
from cochain_dimensions import colour_traces
from degree_eleven_rotations import rotation_character
from degree_ten_census import digest, read
from degree_twelve_exact_charges import level26
from orbit_level import dimensions
from polarized_cochains import polarized_column
from review_rotation_minors import checked_minor, highest_dimensions
from review_schur_census import coefficients
from rotation_minors import native_inputs, seed_for
from schur_characters import branching
from schur_survivors import parity_index


def cartan_bounds(repository, data, archive_path, receipt, *, colours=3, degree=12, require_injective=False):
    _, sources = native_inputs(repository)
    checked = read(receipt)
    with ZipFile(archive_path) as z:
        scope = json.loads(z.read("scope.json"))
        weights = [r["weight"] for r in checked["weights"]]
        if (scope["weights"] != weights or scope["source_sha256"] != sources
                or (scope["colours"], scope["prime"]) != (colours, 1000003)
                or (checked["colours"], checked["minor_prime"], checked["check_prime"]) != (colours, 1000003, 1000033)
                or checked["archive_sha256"] != digest(archive_path)
                or checked["cochains_sha256"] != digest(data / f"su{colours}-cochains.csv.gz")):
            raise ValueError("The two-prime rotation receipt and its source archive differ")
        members = ["scope.json"]
        bounds = {}
        for r in checked["weights"]:
            w = tuple(r["weight"])
            level = 2*degree + sum(w[:2])
            tag = "-".join(map(str, w))
            dims = highest_dimensions(dimensions(data, colours, level), w)
            if (sum(w) != degree or w in bounds or len(r["lengths"]) != degree
                    or r["second_seed"] != seed_for(colours, 1000033, tag + "/chain")):
                raise ValueError("Invalid highest-weight rotation")
            upper = [0]
            last = 0
            for y, b in enumerate(r["lengths"], 1):
                member = f"{tag}/{y}.json"
                members.append(member)
                raw = json.loads(z.read(member))
                if (raw["sector"] != list(w[2:] + w[:2]) or raw["gauge"] != f"SU{colours}"
                        or raw["mode"] != "classical_Cartan_kernel" or raw["length"] != y
                        or raw["j"] != level or raw["prime"] != 1000003
                        or raw["seed"] != seed_for(colours, 1000003, member) or raw["cochains"] != dims[y]):
                    raise ValueError("A rotation minor has different coordinates")
                incoming = outgoing = joint = 0
                if dims[y]:
                    if (raw["parent"], raw["next"]) != (dims[y-1], dims[y+1]):
                        raise ValueError("The rotation omits an adjacent finite-colour space")
                    incoming = checked_minor(raw["incoming"], dims[y], dims[y-1], 1000003)
                    outgoing = checked_minor(raw["outgoing"], dims[y+1], dims[y], 1000003)
                    joint = checked_minor(raw["outgoing_and_Cartan"], raw["stacked_rows"], dims[y], 1000003)
                if (b["length"], b["cochains"], b["incoming"], b["outgoing"], b["joint"],
                        b["kernel_upper"], last) != (y, dims[y], incoming, outgoing, joint,
                                                     dims[y]-incoming-joint, incoming):
                    raise ArithmeticError("The independent second-prime chain differs")
                if require_injective and dims[y] != incoming + joint:
                    raise ArithmeticError(("The Cartan minor leaves a kernel", w, y))
                upper.append(dims[y]-incoming-outgoing)
                last = outgoing
            bounds[w] = upper
        if sorted(z.namelist()) != sorted(members):
            raise ValueError("The rotation archive has missing or duplicate members")
    return bounds


def edge_bounds(repository, data, path, *, colours=3, degree=12):
    with ZipFile(path) as z:
        if sorted(z.namelist()) != ["minors.json", "review.json"]:
            raise ValueError("Unexpected adjacent-edge archive members")
        first, check = [json.loads(z.read(k)) for k in ("minors.json", "review.json")]
    w = tuple(check["weight"])
    tag = "-".join(map(str, w))
    _, native = native_inputs(repository)
    package = Path(__file__).resolve().parent
    expected = {**native, "adjacent_rotation.cpp": digest(package/"adjacent_rotation.cpp")}
    builds = [("adjacent_edge_minor.cpp",), ("sparse_adjacent_edge.cpp", "sparse_minor.cpp"),
              ("streamed_adjacent_edge.cpp",)]
    names = tuple(sorted(first["edge_source_sha256"]))
    if names not in builds or first["edge_source_sha256"] != {k:digest(package/k) for k in names}:
        raise ValueError("The native minor implementation differs")
    edge_review = dict(after_length=6 if names == ("adjacent_edge_minor.cpp",) else 0,
                       source_sha256={"review_adjacent_edge.cpp":digest(package/"review_adjacent_edge.cpp")})
    start = check["edge_review"].get("compact_from")
    if start is not None:
        if type(start) is not int or not edge_review["after_length"] < start <= degree:
            raise ValueError("Invalid compact review interval")
        if start == edge_review["after_length"]+1:
            edge_review["source_sha256"].clear()
        edge_review["compact_from"] = start
        edge_review["source_sha256"]["compact_adjacent_review.cpp"] = digest(package/"compact_adjacent_review.cpp")
    level = 2*degree + sum(w[:2])
    if (len(w) != 5 or min(w) < 0 or sum(w) != degree or check["level"] != level
            or (check["colours"], check["prime"], check["check_prime"]) != (colours, 1000003, 1000033)
            or check["source_sha256"] != expected or check["edge_review"] != edge_review
            or check["character_sha256"] != digest(data/f"su{colours}-cochains.csv.gz")
            or check["check_seed"] != seed_for(colours, 1000033, tag + "/chain")
            or (first["mode"], first["gauge"], first["sector"], first["j"], first["prime"]) !=
               ("adjacent_rotation_minors", f"SU{colours}", list(w[2:] + w[:2]), level, 1000003)
            or first["seed"] != seed_for(colours, 1000003, tag + "/adjacent") or len(first["edges"]) != degree):
        raise ValueError("The adjacent differential and its independent review have different inputs")
    dims = highest_dimensions(dimensions(data, colours, level), w)
    upper, incoming = [0], 0
    for y, (edge, b) in enumerate(zip(first["edges"], check["lengths"], strict=True), 1):
        if ((edge["length"], edge["source"], edge["target"]) != (y, dims[y], dims[y+1])
                or edge["seed"] != seed_for(colours, 1000003, tag + f"/minor/{y}")):
            raise ValueError("A native edge has different coordinates")
        outgoing = checked_minor(edge["minor"], dims[y+1], dims[y], 1000003)
        h = dims[y]-incoming-outgoing
        if (h < 0 or (b["length"], b["dimension"], b["incoming"], b["outgoing"], b["cohomology_upper"])
                != (y, dims[y], incoming, outgoing, h)):
            raise ArithmeticError("The original minors and the fresh-prime rank differ")
        upper.append(h)
        incoming = outgoing
    return w, upper


def calculate(repository, data, source, rotations, review, edges):
    names = ("su3-degree12-exact-charges.json", "su3-levels25-26-indices.json",
             "su3-degree11-complete.json", "su3-cochains.csv.gz")
    prior, indices, pages = [read(data/name) for name in names[:-1]]
    pins = {name:digest(data/name) for name in names}
    if (any(prior["input_sha256"][k] != pins[k] for k in names[1:])
            or min(pages["vanishing_through_level"].values()) < 26):
        raise ValueError("The finite cochain character or the level-26 page exclusions differ")
    bounds = cartan_bounds(repository, data, rotations, review)
    for path in sorted(edges):
        w, upper = edge_bounds(repository, data, path)
        if w in bounds:
            raise ValueError("A highest-weight differential was counted twice")
        bounds[w] = upper
    for path in (rotations, review, *edges):
        if path.name in pins:
            raise ValueError("Two distinct inputs must have distinct names")
        pins[path.name] = digest(path)

    shapes, table = coefficients(12, repository)
    colour = colour_traces(repository)
    from exact_dims import character

    @cache
    def signed(shape):
        columns = [polarized_column(3, shape, y, colour, character) for y in range(13)]
        return [sum(p * (-1)**y * b[p] for y, b in enumerate(columns)) for p in (-1, 1)]

    known = {tuple(r["diagram"]): r["by_length"] for r in prior["known_diagrams"]}
    initial = set(known)
    types = {w:rotation_character(w, shapes) for w in bounds}
    witnesses = []
    for w, upper in sorted(bounds.items()):
        lower = sum(m * sum(map(abs, signed(s))) for s, m in types[w].items())
        if min(upper) < 0 or lower != sum(upper):
            raise ArithmeticError(("The characteristic-zero bounds do not meet", w, lower, upper))
        witnesses.append(dict(weight=w, by_length=upper, euler_lower=lower))

    pending = set(bounds)
    while pending:
        selectable = [w for w in sorted(pending) if len(types[w].keys() - known.keys()) <= 1]
        if not selectable:
            raise ArithmeticError("The supplied rotations do not separate the missing Taylor diagrams")
        for w in selectable:
            m = types[w]
            new = m.keys() - known.keys()
            residual = [v - sum(k*known[s][y] for s,k in m.items() if s in known)
                        for y,v in enumerate(bounds[w])]
            if new:
                s, = new
                if min(residual) < 0 or any(v % m[s] for v in residual):
                    raise ArithmeticError("Nonintegral Taylor multiplicity")
                v = [x//m[s] for x in residual]
                if [sum(v[1::2]), sum(v[::2])] != signed(s):
                    raise ArithmeticError("The length multiplicities miss a conjugation parity")
                known[s] = v
            elif any(residual):
                raise ArithmeticError("Two rotations yield different length multiplicities")
            pending.remove(w)

    ordinary = dimensions(data, 3, 26)
    resolved, charges, lengths = {}, [], []
    for w, cochains in sorted(ordinary.items()):
        signed_pair = parity_index(cochains, sum(w))
        if sum(w) == 12:
            mult = branching(w)
            if table[w] != [mult.get(s, 0) for s in shapes]:
                raise ArithmeticError("Strip tableaux and signed cycle multiplicities differ")
            if not mult.keys() <= known.keys():
                continue
            h = [sum(k*known[s][y] for s,k in mult.items()) for y in range(13)]
            if [sum(h[1::2]), sum(h[::2])] != signed_pair:
                raise ArithmeticError("The ordinary cochain character differs from the Taylor reconstruction")
            lengths.append(dict(weight=w, by_length=h))
            resolved[w] = sum(h)
        charges.append(dict(weight=w, negative=signed_pair[0], positive=signed_pair[1]))
    result = level26(data, highest_columns(source, 3), resolved, indices["levels"]["26"])
    existing = {tuple(r["weight"]):r["permanent_by_length"] for r in prior["charges"] if r["level"] == 26}
    by_weight = {r["weight"]:r["by_length"] for r in lengths}
    if (any(by_weight.get(w) != h for w,h in existing.items())
            or len(charges) != result["complete_charges"]
            or sum(r["negative"]+r["positive"] for r in charges) != result["permanent"]):
        raise ArithmeticError("The level-26 total or a previously certified length vector differs")
    return dict(colours=3, level=26, input_sha256=dict(sorted(pins.items())),
                derivative_free_blob=prior["derivative_free_blob"], witnesses=witnesses,
                additional_diagrams=[dict(diagram=s, by_length=known[s]) for s in sorted(known.keys()-initial)],
                degree_twelve=lengths, charges=charges, level26=result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--rotations", type=Path, required=True)
    p.add_argument("--review", type=Path, required=True)
    p.add_argument("--edges", nargs="*", type=Path, default=[])
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    a = p.parse_args()
    result = calculate(a.repository.resolve(), a.data, a.source, a.rotations, a.review, a.edges)
    raw = (json.dumps(result, indent=2) + "\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes() != raw:
        raise ArithmeticError("The level-26 reconstruction differs")
    print(result["level26"]["complete_charges"], result["level26"]["permanent"], flush=True)
