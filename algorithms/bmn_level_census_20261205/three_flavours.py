"""Certify rational cohomology in three-flavour ordinary weights by adjacent native image minors."""
import argparse
from hashlib import sha256
import json
from math import ceil, comb
from pathlib import Path
import random

import numpy as np
from modular_minors import determinant

from three_flavour_products import ordinary_dimensions, proper_products
from two_flavours import PRIME, native


def target_frames(repository, libraries, group, dimensions, needed, seed):
    frames = {}
    for degree, count in sorted(dimensions.items()):
        k = degree+2 if degree else 0
        points = ceil((min(count,needed)+8)/comb(k,degree))
        frame, derivative = native(repository,libraries,group,degree,points,k,seed+71*degree)
        frames[degree] = (frame, derivative)
    return frames


def boundary(repository, libraries, group, weight, spin, dimensions, needed):
    from extend_rows_binary64_exact_v1 import extend_rows
    from fortuity.bmn.words import contents_of_sector
    from invariants import trace_monomials

    seed = 2026120600 + 1009*weight[1] + 391*weight[2] + 7919*spin
    frames = target_frames(repository, libraries, group, dimensions, needed, seed)
    rows = [(sum(content[3:6]), w) for content in contents_of_sector((spin,*weight))
            for paths, w in trace_monomials(content) if not paths]
    random.Random(seed).shuffle(rows)
    columns = sum(frame.ncols for frame,_ in frames.values())
    previous = np.empty((0,columns), dtype=np.int64)
    pivots, selected, witnesses = [], [], []
    for start in range(0,len(rows),96):
        batch = rows[start:start+96]
        parts = []
        for degree,(frame,derive) in frames.items():
            part = np.zeros((len(batch),frame.ncols), dtype=np.int64)
            indices = [i for i,(d,_) in enumerate(batch) if abs(d-degree)==1]
            if indices:
                part[indices] = derive([batch[i][1] for i in indices])
            parts.append(part)
        matrix = np.concatenate(parts,axis=1)
        previous,pivots,new = extend_rows(previous,pivots,matrix,PRIME)
        selected.extend(matrix[i].astype("<u4") for i in new)
        witnesses.extend(batch[i][1] for i in new)
        if len(pivots) >= needed:
            break
    values = np.asarray(selected,dtype="<u4").reshape(len(pivots),columns)
    det = determinant(values[:,pivots],PRIME)
    if not det or len(pivots)>needed:
        raise ArithmeticError("The boundary minor contradicts a certified upper bound")
    return dict(spin=spin,seed=seed,frames=[dict(degree=d,k=f.k,points=f.P) for d,(f,_) in frames.items()],
                witnesses=witnesses,evaluation_columns=pivots,determinant=det,
                full_evaluation_sha256=sha256(values.tobytes()).hexdigest())


def solve(repository, libraries, characters, weight, points, folder):
    group = characters["group"]
    if not weight[0] >= weight[1] >= weight[2] >= 0:
        raise ValueError("Supply a dominant nonnegative flavour weight")
    native(repository,libraries,group,0,1,0,0)
    pieces = ordinary_dimensions(characters,weight)
    dims = [sum(p.values()) for p in pieces]
    proper = []
    for spin in range(len(dims)):
        record = proper_products(group,weight,spin,points,2026120601+spin)
        proper.append(record)
    lower = [len(r["witnesses"]) for r in proper]
    ranks = [0]
    images = []
    for spin in range(1,len(dims)):
        needed = min(dims[spin-1]-lower[spin-1]-ranks[-1],dims[spin]-lower[spin])
        if needed < 0:
            raise ArithmeticError("The product and boundary subspaces exceed the cochain dimension")
        result = boundary(repository,libraries,group,weight,spin,pieces[spin-1],needed) if needed else None
        images.append(result)
        ranks.append(len(result["witnesses"]) if result else 0)
        print(group,weight,spin,ranks[-1],needed,flush=True)
    upper = [n-out-inc for n,out,inc in zip(dims,ranks,ranks[1:]+[0])]
    packet = dict(group=group,level=characters["level"],weight=weight,prime=PRIME,dimensions=dims,
                  products=proper,images=images,proper_lower=lower,cohomology_upper=upper,
                  complete=upper==lower)
    print("cohomology", lower, upper,flush=True)
    folder.mkdir(parents=True,exist_ok=True)
    path = folder/("-".join(map(str,weight))+".json")
    tmp = path.with_suffix(".writing")
    tmp.write_text(json.dumps(packet,separators=(",",":"))+"\n")
    tmp.replace(path)
    return packet


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("repository","libraries","characters","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--weight",type=int,nargs=3,action="append",required=True)
    parser.add_argument("--points",type=int,default=64)
    args = parser.parse_args()
    if args.points < 1:
        parser.error("--points must be positive")
    for weight in args.weight:
        solve(args.repository.resolve(),args.libraries.resolve(),json.loads(args.characters.read_bytes()),
              tuple(weight),args.points,args.out.resolve())
