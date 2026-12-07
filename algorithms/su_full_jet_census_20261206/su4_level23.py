"""Four-colour level-23 cohomology from rotation minors and parity-refined Taylor characters."""
import argparse
from collections import Counter
import json
from pathlib import Path

from cochain_dimensions import colour_traces
from degree_eleven_rotations import rotation_character
from degree_ten_census import digest, read
from level26_cohomology import cartan_bounds, edge_bounds
from orbit_level import dimensions
from polarized_cochains import polarized_column
from review_orbit_level import THEOREM_SHA256
from review_schur_census import coefficients
from schur_characters import branching
from schur_census import characters
from schur_survivors import parity_index


def calculate(repository, data, rotations, edges):
    names = ("su4-cochains.csv.gz", "su4-degree10-census.json", "su4-degree11-balanced.json",
             "su4-taylor-hooks.json", "su4-full-window-hooks.json", "su4-degree12-restriction.json",
             "su4-schur-survivors.json")
    pins = {k:digest(data/k) for k in names}
    ten, balanced, hooks, all_hooks, previous, lower_degrees = [read(data/k) for k in names[1:]]
    nine = next(row for row in lower_degrees["degrees"] if row["degree"]==9)
    if (ten["colours"] != 4 or balanced["colours"] != 4 or len(ten["degree_ten"]["detected"]) != 42
            or nine["diagram_count"] != len(nine["detected"]) or any(ten["remaining_charge_arrows"]["23"].values())
            or ten["cartan_theorem_sha256"] != THEOREM_SHA256 or balanced["cartan_theorem_sha256"] != THEOREM_SHA256
            or all_hooks["theorem_sha256"] != THEOREM_SHA256 or digest(repository/"algorithms/perturbative_cartan_targets.md") != THEOREM_SHA256
            or any(all_hooks["input_sha256"][k] != pins[k] for k in names[:4])
            or previous["input_sha256"][names[4]] != pins[names[4]]):
        raise ValueError("The preceding cohomology, page or full-window evidence differs")
    shapes, weights = coefficients(11, repository)
    colour = colour_traces(repository)
    from exact_dims import character
    counts = {}
    for shape in shapes:
        columns = [polarized_column(4,shape,y,colour,character) for y in range(12)]
        counts[shape] = [sum(p*(-1)**y*row[p] for y,row in enumerate(columns)) for p in (-1,1)]
    widths = {r["first_row"] for r in [*hooks["hooks"],*all_hooks["new_diagrams"]] if r["degree"]==11}
    known = {s for s in shapes if s[0]<=3 or (s[0] in widths and (len(s)==1 or s[1]==1))}
    if sum(s[0]<=3 for s in known) != balanced["diagrams"]:
        raise ValueError("The derivative-free Taylor diagrams differ")

    witnesses = {}
    def add(weight, upper, injected):
        if weight in witnesses:
            raise ValueError("A rotation weight was supplied more than once")
        mult = rotation_character(weight,shapes)
        euler = sum(m*sum(abs(v) for v in counts[s]) for s,m in mult.items())
        if (sum(upper) != euler or min(upper)<0 or any(min(counts[s])<0 for s in mult)
                or [sum(upper[1::2]),sum(upper[::2])] !=
                   [sum(m*counts[s][i] for s,m in mult.items()) for i in range(2)]):
            raise ArithmeticError(("The adjacent bounds do not saturate both parity indices",weight))
        witnesses[weight] = (mult,upper,injected)

    for packet,receipt in rotations:
        for w,h in cartan_bounds(repository,data,packet,receipt,colours=4,degree=11,require_injective=True).items():
            add(w,h,True)
    for packet in edges:
        w,h = edge_bounds(repository,data,packet,colours=4,degree=11)
        add(w,h,False)
    for path in [*(p for pair in rotations for p in pair),*edges]:
        if path.name in pins:
            raise ValueError("Duplicate input filename")
        pins[path.name] = digest(path)

    saturated, detected = set(known), set(known)
    for mult,_,injected in witnesses.values():
        saturated.update(mult)
        if injected:
            detected.update(mult)
    ordinary = characters(data/names[0],11)
    by_level = {}
    for w,row in ordinary.items():
        if sum(w) != 11:
            continue
        j = 22+sum(w[:2])
        mult = branching(w)
        expected = parity_index(row,11)
        if ([mult.get(s,0) for s in shapes] != weights[w]
                or [sum(m*counts[s][i] for s,m in mult.items()) for i in range(2)] != expected):
            raise ArithmeticError("The polarized, strip and ordinary finite characters differ")
        b = by_level.setdefault(j,Counter())
        b.update(charges=1, exact_charges=int(mult.keys()<=saturated),
                 prior=sum(m*sum(counts[s]) for s,m in mult.items() if s in known),
                 detected=sum(m*sum(counts[s]) for s,m in mult.items() if s in detected))
    old = balanced["degree_eleven_permanent_lower"] + all_hooks["additional_by_degree"]["11"]
    if sum(r["prior"] for r in by_level.values()) != old:
        raise ArithmeticError("The old degree-eleven contributions do not partition the window")
    level = dimensions(data,4,23)
    charges = []
    degrees = {}
    for w,row in sorted(level.items()):
        q = sum(w)
        if q not in (8,9,10,11):
            raise ValueError("Unexpected Taylor degree at level 23")
        signed = parity_index(row,q)
        if min(signed)<0:
            raise ArithmeticError("An ordinary parity Euler index has an unexpected sign")
        exact = q<11 or branching(w).keys()<=saturated
        charges.append(dict(weight=w,negative=signed[0],positive=signed[1],exact=exact))
        b = degrees.setdefault(q,Counter())
        b.update(charges=1,exact_charges=int(exact),exact_dimension=sum(signed) if exact else 0,
                 permanent_lower=sum(signed))
    if degrees[11]["exact_charges"] != by_level[23]["exact_charges"]:
        raise ArithmeticError("The two charge inventories differ")
    total = sum(r["permanent_lower"] for r in degrees.values())
    # All pages vanish at level 23, including its still unresolved charge columns.
    gain = sum(r["detected"]-r["prior"] for r in by_level.values())
    gain += degrees[11]["permanent_lower"]-by_level[23]["detected"]
    if gain<0:
        raise ArithmeticError("Earlier certified dimensions were lost")
    return dict(colours=4, level=23, input_sha256=dict(sorted(pins.items())),
                rotation_bounds=[dict(weight=w, by_length=h, cartan_injective=inj,
                                      diagrams=[dict(shape=s,multiplicity=m) for s,m in sorted(mult.items())])
                                 for w,(mult,h,inj) in sorted(witnesses.items())],
                additional_diagrams=[dict(diagram=s,negative=counts[s][0],positive=counts[s][1],
                                          cartan_injective=s in detected) for s in sorted(saturated-known)],
                by_degree=dict(sorted(degrees.items())),charges=charges,permanent_lower=total,
                exact_charges=sum(r["exact_charges"] for r in degrees.values()),
                exact_dimension=sum(r["exact_dimension"] for r in degrees.values()),
                cumulative_through_23_lower=ten["level22"]["cumulative_permanent"]+total,
                degree_eleven_by_level=dict(sorted(by_level.items())),previous_full_window_lower=previous["full_window_permanent_lower"],
                full_window_permanent_lower=previous["full_window_permanent_lower"]+gain)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--rotation",nargs=2,type=Path,action="append",default=[],metavar=("ARCHIVE","REVIEW"))
    parser.add_argument("--edge",type=Path,action="append",default=[])
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(),args.data,args.rotation,args.edge)
    raw = (json.dumps(result,indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The four-colour level-23 census differs")
    print(result["exact_charges"], result["exact_dimension"], result["permanent_lower"], result["full_window_permanent_lower"])
