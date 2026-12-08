"""Transport the balanced proper-product basis to the full four-colour one-dot character."""
import argparse
import json
from pathlib import Path

from bmn_sources import flavour_character, weight_multiplicity
from degree_ten_census import digest, read
from orbit_level import dimensions, dominant
from schur_characters import branching
from schur_survivors import parity_index


def calculate(data, census_path, packet, receipt):
    native = data/"su4-cochains.csv.gz"
    parents = data/"su4-level20-parents-review.json"
    older = data/"su4-level23-four-rotations.json"
    sources = data/"su4-bmn-sources.json"
    pins = {p.name:digest(p) for p in (native, parents, older, sources, census_path, packet, receipt)}
    census, basis, check = map(read, (census_path, packet, receipt))
    w = (1,0,4,3,3)
    if (census["colours"] != 4 or census["level"] != 23
            or census["input_sha256"][native.name] != pins[native.name]
            or census["exact_charges"] != len(census["charges"])
            or census["exact_dimension"] != census["permanent_lower"]
            or check["packet_sha256"] != pins[packet.name]
            or any((r["colours"], r["level"], tuple(r["weight"])) != (4,23,w) for r in (basis,check))
            or basis["inputs"] != check["inputs"] or check["inputs"]["character_sha256"] != pins[native.name]
            or check["inputs"]["base_sha256"] != read(parents)["representative_sha256"]):
        raise ValueError("The native ranks, parent cycles or product determinants differ")
    dims = dimensions(data,4,23)
    one = {v:dy for v,dy in dims.items() if sum(v[:2]) == 1}
    stored = {tuple(r["weight"]):r for r in census["charges"]}
    if set(stored) != set(dims) or len(stored) != len(census["charges"]):
        raise ValueError("The exact dimensions omit or repeat a native charge")
    sectors = check["lengths"]
    if (check["products_lower"] != basis["products_lower"]
            or check["products_lower"] != parity_index(one[w],11)
            or len(sectors) != len({b["length"] for b in sectors})
            or len(sectors) != len(basis["nonzero_sectors"])):
        raise ValueError("The balanced product ranks differ")
    for a,b in zip(sectors,basis["nonzero_sectors"], strict=True):
        if (a != {k:b[k] for k in ("length","parity","products","determinant")}
                or b["dimension"] != a["products"] or not 0 < a["determinant"] < 1000003):
            raise ArithmeticError("A balanced product minor is singular or has a different order")
    # Every nonzero proper-product quotient would contain this balanced weight.
    physical = []
    for v in sorted({dominant(v) for v in one}):
        m = weight_multiplicity(v[2:],w[2:])
        if v[:2] != (1,0) or m <= 0 or flavour_character(v[2:])[w[2:]] != m:
            raise ArithmeticError("A physical representation escapes the balanced charge")
        physical.append(dict(highest=v, balanced_multiplicity=m))
    total = 0
    for v, dy in one.items():
        r = stored[v]
        if not r["exact"] or [r["negative"],r["positive"]] != parity_index(dy,11):
            raise ArithmeticError("An ordinary charge does not attain its parity indices")
        total += r["negative"] + r["positive"]
    if total != census["by_degree"]["11"]["exact_dimension"]:
        raise ArithmeticError("The one-dot cohomology dimension differs")
    shapes = branching(w)
    if shapes.keys() != set().union(*(branching(v).keys() for v in one)):
        raise ArithmeticError("A Taylor diagram escapes the balanced charge")
    previous = {tuple(r["diagram"]) for r in read(older)["additional_diagrams"] if r["cartan_injective"]}
    added = []
    for r in census["additional_diagrams"]:
        s = tuple(r["diagram"])
        if s not in previous:
            if s not in shapes:
                raise ArithmeticError("A proposed Cartan detection is absent from the product minor")
            added.append(dict(diagram=s, negative=r["negative"], positive=r["positive"],
                              balanced_multiplicity=shapes[s]))
    parent = read(sources)["by_level"]["20"]
    if parent["classical"] != parent["gravitons"] or len(one) != 2*parent["ordinary_charges"]:
        raise ArithmeticError("The one-dot translation domain is incomplete")
    return dict(colours=4, level=23, input_sha256=pins, balanced_weight=w,
                balanced_length_minors=sectors, rotation_weights=physical,
                additional_cartan_diagrams=added, ordinary_charges=len(one),
                cohomology=total, products=total, translations=2*parent["classical"],
                intersection=2*parent["classical"], joint_quotient=0)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--census", type=Path, required=True)
    p.add_argument("--packet", type=Path, required=True)
    p.add_argument("--receipt", type=Path, required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    a = p.parse_args()
    record = calculate(a.data, a.census, a.packet, a.receipt)
    raw = (json.dumps(record,indent=2)+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif raw != a.verify.read_bytes():
        raise ArithmeticError("The one-dot product transport differs")
    print(record["ordinary_charges"],record["products"],record["translations"])
