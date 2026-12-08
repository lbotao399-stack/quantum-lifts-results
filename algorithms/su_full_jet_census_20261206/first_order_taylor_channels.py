"""Bound the surviving first-order maps by Taylor diagram, length and colour conjugation."""
import argparse
from collections import Counter
from functools import cache
from hashlib import sha256
import json
from pathlib import Path

from cochain_dimensions import colour_traces
from degree_eleven_rotations import rotation_character
from degree_ten_census import digest, read
from exact_window_charges import known_lengths
from narrow_taylor_ward import highest_weight
from polarized_cochains import polarized_column
from reverse_taylor_bound import INPUTS
from rotation_page_indices import permanent_diagrams
from schur_characters import partitions
from schur_census import characters


def partner(shape):
    if len(shape) < 3 or shape[2] != 3:
        return None
    return (shape[0]+1, shape[1]+1, *shape[3:])


def calculate(repository, data, n, source, census, identity, receipt):
    index_file = data/("su4-one-dot-page-indices.json" if n == 4 else "su3-rotation-page-indices.json")
    index = read(index_file)
    coefficients, replay = read(identity), read(receipt)
    slots = coefficients["degree"]
    encoded = json.dumps(coefficients["coefficients"],separators=(",",":")).encode()
    if (coefficients["input_sha256"] != INPUTS or replay["input_sha256"] != INPUTS
            or (replay["degree"], replay["spin"], replay["flavour"]) != (slots, 0, 1)
            or (coefficients["colours"],coefficients["spin"],coefficients["flavour"],replay["colours"]) != (3,0,1,4)
            or replay["packet_sha256"] != digest(identity) or replay["equations"] <= 0
            or replay["coefficient_sha256"] != sha256(encoded).hexdigest()
            or any(v["colour_separation"]["determinant"] != -1 for v in (coefficients,replay))):
        raise ValueError("The native Ward coefficients and separating-colour replay differ")
    lengths, pins = known_lengths(data, n, source, census)
    cutoff = index["cutoff"]
    full = characters(data/f"su{n}-cochains.csv.gz", cutoff//2)
    protected, partial, _, parent_pins = permanent_diagrams(repository, data, n, full, n==4)
    if parent_pins != index["input_sha256"] or index["colours"] != n:
        raise ValueError("The permanent Taylor subspaces differ from the input page calculation")
    pins.update(parent_pins)
    pins.update({p.name:digest(p) for p in (index_file, identity, receipt, data/"reverse-ward-nine.json")})
    colour = colour_traces(repository)
    from exact_dims import character

    @cache
    def types(w):
        return rotation_character(w, [s for s in partitions(sum(w)) if len(s)<3 or s[2]<=3])

    @cache
    def capacities(shape):
        q = sum(shape)
        finite = [polarized_column(n, shape, y, colour, character) for y in range(q+1)]
        if shape not in lengths:
            return finite
        h = lengths[shape]
        signed = [sum(p*(-1)**y*row[p] for y,row in enumerate(finite)) for p in (-1,1)]
        if [sum(h[1::2]), sum(h[::2])] == signed:
            return [{p: h[y] if p == (-1)**y else 0 for p in (-1,1)} for y in range(q+1)]
        return [{p: min(row[p], h[y]) for p in (-1,1)} for y,row in enumerate(finite)]

    def target_capacity(shape, y, p):
        if shape in partial:
            # The sole unprotected narrow copy is negative at length nine.
            if (n, shape) != (3, (3,3,3,3)):
                raise ValueError("An unclassified partial Cartan kernel entered the window")
            return int((y,p)==(9,-1))
        return capacities(shape)[y][p]

    arrows = []
    for source_weight, target_weight in index["possible_arrows"]:
        w, t = tuple(source_weight), tuple(target_weight)
        order = t[0]-w[0]
        if order != 1:
            continue
        q = sum(w)
        if t != (w[0]+1,w[1]+1,*(k-1 for k in w[2:])) or sum(t) != q-1:
            raise ArithmeticError("A first differential has different native weight shifts")
        sources = {s:m for s,m in types(w).items() if s[0]>3 and s not in protected}
        targets = {s:m for s,m in types(t).items() if s not in protected}
        pairs = []
        for s,m in sources.items():
            u = partner(s)
            if u is None or u not in targets:
                continue
            hw = highest_weight(s)
            if highest_weight(u) != (hw[0]+1,hw[1]+1,*(k-1 for k in hw[2:])) or targets[u] != m:
                raise ArithmeticError("A determinant character failed to transport the rotation multiplicity")
            pairs.append((s,u,m))
        upper = []
        for y in range(1,q):
            for p in (-1,1):
                if q-y+2 <= slots:
                    bound = sum(m*min(capacities(s)[y][p],target_capacity(u,y,p)) for s,u,m in pairs)
                else:
                    left = sum(m*capacities(s)[y][p] for s,m in sources.items())
                    right = sum(m*target_capacity(u,y,p) for u,m in targets.items())
                    bound = min(left,right)
                if bound:
                    upper.append([y,p,bound])
        arrows.append(dict(source=w,target=t,level=2*q+sum(w[:2]),rank_upper=sum(row[2] for row in upper),
                           possible_by_length_and_parity=upper,
                           ward_partners=[[s,u,m] for s,u,m in sorted(pairs)]))
    counts = {}
    for row in arrows:
        bucket = counts.setdefault(row["level"],Counter())
        bucket.update(tested=1,excluded=int(row["rank_upper"]==0),remaining=int(row["rank_upper"]>0))
    return dict(colours=n,cutoff=cutoff,ward_input_slots=slots,input_sha256=dict(sorted(pins.items())),
                by_level=dict(sorted(counts.items())),arrows=arrows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--colours",type=int,choices=(3,4),required=True)
    for name in ("source","census","identity","receipt"):
        p.add_argument("--"+name,type=Path,required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    a=p.parse_args()
    result=calculate(a.repository.resolve(),a.data,a.colours,a.source,a.census,a.identity,a.receipt)
    raw=(json.dumps(result,separators=(",",":"))+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes()!=raw:
        raise ArithmeticError("The first-order map inventory differs")
    print(result["by_level"],flush=True)
