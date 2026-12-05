"""Find native source directions outside a supplied frame by opening both cubic halves."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from flint import nmod_mat

from marked_bank import P, PAIRS, assignment, generators
from cubic_boundaries import corners, evaluate_group, patterns, recipe_bank
from trace_boundaries import independent


def source_frame(packets):
    blocks, seeds, pivots = [], None, None
    for path in packets:
        packet = json.loads(gzip.decompress(path.read_bytes()))
        if seeds is None:
            seeds = packet["point_seeds"]
        if (seeds != packet["point_seeds"] or packet["prime"] != P or
                sum(len(block) for block in blocks) != packet.get("previous_rank",0)):
            raise ValueError("Incompatible native predecessor packets")
        if packet["rows"]:
            blocks.append(np.array(packet["rows"], dtype=np.int64))
        pivots = packet["selected_columns"]
    return seeds, np.vstack(blocks), pivots


def vanishing_forms(rows, columns, count, seed):
    frame = nmod_mat(rows[:,columns].tolist(),P)
    if not frame.det():
        raise ArithmeticError("Original-coordinate source minor is singular")
    random = np.random.default_rng(seed)
    forms = random.integers(0,P,size=(rows.shape[1],count),dtype=np.int64)
    residual = rows @ forms % P
    correction = frame.solve(nmod_mat(residual.tolist(),P))
    forms[columns] = (forms[columns] - np.array(correction.tolist(),dtype=np.int64)) % P
    if np.any(rows @ forms % P):
        raise ArithmeticError("A separating probe fails to annihilate the known native sources")
    return forms


def run(paths, width, size, seed, cross, mark, count, out):
    seeds,rows,pivots = source_frame(paths)
    forms = vanishing_forms(rows,pivots,count,202612059963)
    basis = generators()
    base = corners(width,P)
    groups = patterns("4333",width,size,seed,mark)
    recipes = recipe_bank(groups,width,cross,mark)
    values = np.zeros((len(recipes),count),dtype=np.int64)
    for t,point in enumerate(seeds):
        first = (assignment(point,basis)%P).astype(np.float64)
        for k in range(count):
            colours = forms[312*t:312*(t+1),k].reshape(6,52)
            marked = (colours @ basis.reshape(52,676) % P).reshape(6,26,26).astype(np.float64)
            matrices = dict(zip(PAIRS,marked))
            sample = np.concatenate([evaluate_group(group,base,first,width,P,cross,mark,matrices)
                                     for group in groups])
            values[:,k] = (values[:,k]+sample) % P
        print(f"{t+1}/{len(seeds)} mixed native evaluations",flush=True)
    chosen = independent(values,P)
    if len(rows)+len(chosen)>999:
        raise ArithmeticError("The native dimension exceeds its character")
    columns = independent(values[chosen].T,P) if chosen else []
    determinant = int(nmod_mat(values[chosen][:,columns].tolist(),P).det()) if chosen else 1
    result = {"shape":[4,3,3,3],"prime":P,"point_seeds":seeds,"base_rank":len(rows),
              "width":width, "size":size,"seed":seed,"cross":cross,"mark":mark,
              "packet_hashes":[sha256(path.read_bytes()).hexdigest() for path in paths],
              "forms":forms.T.tolist(),"count":len(recipes),"additional_rank":len(chosen),
              "selected_recipe_ids":chosen,"selected_recipes":[recipes[i] for i in chosen],
              "residuals":values[chosen].tolist(),"selected_forms":columns,"determinant":determinant}
    out.write_bytes(gzip.compress(json.dumps(result,separators=(",",":")).encode(),mtime=0))
    print(f"additional native source rank {len(chosen)}, determinant {determinant}",flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet", type=Path,action="append",required=True)
    parser.add_argument("--width",type=int,choices=(3,4),default=4)
    parser.add_argument("--size",type=int,default=3)
    parser.add_argument("--seed",type=int,default=202612051747)
    parser.add_argument("--cross",action="store_true")
    parser.add_argument("--mark",choices=("four","four-one"),default="four")
    parser.add_argument("--forms",type=int,default=5)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    run(args.packet,args.width,args.size,args.seed,args.cross,args.mark,args.forms,args.out)
