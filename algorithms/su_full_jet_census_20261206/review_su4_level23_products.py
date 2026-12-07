"""Recover the level-23 quotient from signed cycles and the two ordinary parent levels."""
import argparse
import json
from pathlib import Path

from bmn_sources import native_factors
from cochain_dimensions import colour_traces
from degree_ten_census import digest, read
from frontier import blocks
from orbit_level import dimensions, dominant
from review_exact_window_charges import contains, cycle_characters
from schur_survivors import parity_index


def check(repository, data, packet):
    record = read(packet)
    if any(Path(k).name != k or digest(data/k) != v for k,v in record["input_sha256"].items()):
        raise ValueError("The recorded product or parent input differs")
    colour_traces(repository)
    from exact_dims import character
    small = read(data/"su4-schur8.json")
    nine, = read(data/"su4-dressing-characters.json")["degrees"]
    bmn = read(data/"su4-bmn-sources.json")
    if (nine["degree"] != 9 or bmn["by_level"]["20"]["gravitons"] != bmn["by_level"]["20"]["classical"]
            or max(sum(w) for w,y in native_factors(repository,4)) >= 10):
        raise ValueError("The derivative-free parent product argument differs")
    proper = {}
    for layer in small["degrees"]:
        for shape,values in zip(layer["diagrams"],layer["multiplicities"],strict=True):
            proper[tuple(shape)] = sum(values[4::5])
    proper.update({tuple(r["diagram"]):sum(r["products"]) for r in nine["diagrams"]})
    parents = {}
    for j in (17,20,23):
        target = dimensions(data,4,j)
        if set(target) != {r[2:7] for r in blocks(4,j) if r[1]==j and r[-2:]==(0,1)}:
            raise ValueError("The independently frozen charge list differs")
        for q in sorted({sum(w) for w in target}):
            select = {w:dy for w,dy in target.items() if sum(w)==q}
            if q <= 9:
                mult = cycle_characters(q,sorted({dominant(w) for w in select}),character)
            for w,dy in select.items():
                h = sum(parity_index(dy,q))
                p = h if q >= 10 else sum(m*proper[s] for s,m in mult[dominant(w)].items())
                parents[w] = h,p
    for dots in ("one","three"):
        receipt = read(data/f"su4-level23-{dots}-dot-products-review.json")
        w = tuple(receipt["weight"])
        if (sum(row["products"] for row in receipt["lengths"]) != parents[w][0]
                or receipt["packet_sha256"] != digest(data/f"su4-level23-{dots}-dot-products.json")
                or any(not contains(dominant(v),w) for v in target if sum(v)==sum(w))):
            raise ArithmeticError("A detected product fails to span its rotation sector")
    rows = []
    for w in sorted(target):
        a,b,*theta = w
        h,p = parents[w]
        plus = parents.get((a-1,b,*theta),(0,0))
        minus = parents.get((a,b-1,*theta),(0,0))
        common = parents.get((a-1,b-1,*theta),(0,0))
        translation,intersection = [x+y-z for x,y,z in zip(plus,minus,common,strict=True)]
        rows.append([list(w),h,p,translation,intersection,h-p-translation+intersection])
    if (rows != record["charges"] or record["columns"] !=
            ["weight","cohomology","products","translations","intersection","joint_quotient"]):
        raise ArithmeticError("The ordinary product or translation ranks differ")
    totals = dict(zip(record["columns"][1:],map(sum,zip(*(v[1:] for v in rows),strict=True)),strict=True))
    totals.update(charges=len(rows),stable_image=totals["cohomology"])
    if totals != record["totals"]:
        raise ArithmeticError("The full level-23 totals differ")
    return dict(packet_sha256=digest(packet), derivative_free_sha256=digest(data/"su4-bmn-sources.json"),
                native_parent_and_target_charges=len(parents),totals=totals)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--packet",type=Path,required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    a=p.parse_args()
    result=check(a.repository.resolve(),a.data,a.packet)
    raw=(json.dumps(result,indent=2)+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif raw != a.verify.read_bytes():
        raise ArithmeticError("The independent level-23 replay differs")
    print(result["totals"],flush=True)
