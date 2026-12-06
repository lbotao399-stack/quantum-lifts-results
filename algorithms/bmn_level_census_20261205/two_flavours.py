"""Compute the original two-flavour classical images from unsigned cochains and proper products."""
import argparse
from hashlib import sha256
import json
from math import ceil, comb
from pathlib import Path
import random
import sys

import numpy as np
from flint import nmod_mat

from cartan_products import run as product_table
from characters import generate

PRIME = 1000003


def native(repository, libraries, group, degree, points, k, seed):
    work = repository/"algorithms/bmn_rank_certificates_20261117/runtime/work"
    sys.path.insert(0,str(work/"sp3-native.nosync"))
    import sp_environment
    import native_bmn_derivation_rank_v1 as symplectic
    import g2_bmn_native_v1 as exceptional
    from fortuity.hwcoh.evalg import Frame
    if group == "Sp3":
        symplectic.HERE = libraries
        frame = Frame(3,points,k,[degree],seed=seed,p=PRIME,group="Sp")
        return frame, lambda words: symplectic.word_images(words,frame)
    if group == "G2":
        exceptional.HERE = libraries
        frame = exceptional.Frame(degree,points,seed,PRIME,k=k)
        return frame, lambda words: exceptional.word_values(words,frame,True)
    raise ValueError(group)


def compare_inputs(group, level, b):
    cochains = generate(group,level)
    products = product_table(group,level)
    degree = level//2
    if not 0 <= b <= degree//2:
        raise ValueError("Select a dominant two-flavour weight")
    dimensions = [0]*(b+1)
    for c in cochains["columns"]:
        if c["weight"][2] or c["weight"][1] > b:
            continue
        for block in c["blocks"]:
            if block["spin"] > b:
                if block["dimension"]:
                    raise ArithmeticError("A two-flavour cochain has excess fermions")
            else:
                dimensions[block["spin"]] += block["dimension"]
    h = [0]*(b+1)
    for block in products["blocks"]:
        if block["b"] == b:
            if block["proper_rank"] != block["cartan_dimension"]:
                raise ValueError("The proposed proper products do not fill the Cartan target")
            h[block["spin"]] = block["proper_rank"]
    return dimensions,h


def compute(repository, libraries, group, level, b, spin, needed):
    # The full cochain dimensions bound the rank. Only lower bounds from
    # actual trace images enter the argument, including for exceptional colour.
    degree = spin-1
    k = degree+2 if degree else 0
    points = ceil((needed+12)/comb(k,degree))
    seed = 2026120507 + b*1009 + spin*7919
    frame, derivative = native(repository,libraries,group,degree,points,k,seed)
    from extend_rows_binary64_exact_v1 import extend_rows
    from invariants import trace_monomials
    content = (level//2-b-spin,b-spin,0,0,0,spin,0)
    words = [traces for paths,traces in trace_monomials(content) if not paths]
    random.Random(seed).shuffle(words)
    previous = np.empty((0,frame.ncols),dtype=np.int64)
    pivots, witnesses, selected, tried = [], [], [], 0
    for start in range(0,len(words),96):
        trial = words[start:start+96]
        values = derivative(trial)
        previous,pivots,rows = extend_rows(previous,pivots,values,PRIME)
        witnesses.extend(trial[i] for i in rows)
        selected.extend(values[i].copy() for i in rows)
        tried += len(trial)
        if len(pivots) >= needed:
            break
    matrix = np.asarray(selected,dtype="<u4").reshape(len(pivots),frame.ncols)
    square = matrix[:,pivots]
    det = int(nmod_mat(square.tolist(),PRIME).det()) if pivots else 1
    if not det:
        raise ArithmeticError("Singular native boundary minor")
    return dict(spin=spin,rank=len(pivots),seed=seed,exterior_generators=k,points=points,
                evaluation_columns=pivots,determinant=det,witnesses=witnesses,
                full_evaluation_sha256=sha256(matrix.tobytes()).hexdigest(),
                available_trace_recipes=len(words),tried=tried)


def run(repository,libraries,group,level,b,folder):
    dimensions,h = compare_inputs(group,level,b)
    folder.mkdir(parents=True,exist_ok=True)
    ranks = [0]
    for s in range(1,b+1):
        bound = dimensions[s-1]-ranks[-1]-h[s-1]
        if bound < 0:
            raise ArithmeticError("Contradictory boundary and Cartan bounds")
        if not bound:
            ranks.append(0)
            continue
        path = folder/f"b{b}-s{s}.json"
        if path.is_file():
            result = json.loads(path.read_bytes())
            if (result["group"],result["level"],result["b"],result["spin"]) != (group,level,b,s):
                raise ValueError("Checkpoint is for a different native charge")
        else:
            result = compute(repository,libraries,group,level,b,s,bound)
            result.update(group=group,level=level,b=b)
            tmp = path.with_suffix(".writing")
            tmp.write_text(json.dumps(result,separators=(",",":"))+"\n")
            tmp.replace(path)
        ranks.append(result["rank"])
        if ranks[-1] > bound:
            raise ArithmeticError("The image and independent closed products exceed the target")
        print(group,b,s,ranks[-1],bound,flush=True)
    upper = [d-r-incoming for d,r,incoming in zip(dimensions,ranks,ranks[1:]+[0])]
    answer = dict(group=group,level=level,b=b,dimensions=dimensions,boundary_rank_lower=ranks,
                  proper_product_lower=h,cohomology_upper=upper,complete=upper==h)
    (folder/f"b{b}.json").write_text(json.dumps(answer,indent=2)+"\n")
    return answer


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("repository","libraries","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--group",choices=("Sp3","G2"),required=True)
    parser.add_argument("--level",type=int,required=True)
    parser.add_argument("--b",type=int,nargs="+",help="Restrict to selected two-flavour columns")
    a=parser.parse_args()
    for b in a.b if a.b is not None else range(a.level//4+1):
        print(run(a.repository.resolve(),a.libraries.resolve(),a.group,a.level,b,a.out.resolve()),flush=True)
