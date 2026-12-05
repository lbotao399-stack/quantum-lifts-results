"""Evaluate signed two-jet graph images in the complete native middle colour frame."""
import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from image_flavour import exterior_coefficients
from determinant_image import PAIRS, points
from traces import P, generators
from covariants import FIRST_SEED, corners
from verify_two import graph_halves, graph_values


def weighted_brackets(terms, brackets):
    by_column = {}
    for term,c in terms.items():
        columns, pair = term[:-1],term[-1]
        if columns not in by_column:
            by_column[columns] = np.zeros((26,26),dtype=np.int64)
        by_column[columns] += c*brackets[PAIRS.index(pair)]
    return [(cols,mat%P) for cols,mat in by_column.items() if np.any(mat%P)]


def run(packet, folder, begin, end, group_begin, group_end, projected):
    raw = packet.read_bytes()
    bank = json.loads(gzip.decompress(raw))
    parity, heights = bank["exchange"],tuple(bank["heights"])
    rules = exterior_coefficients(bank["shape"],parity,projected)
    native = generators()
    sparse = csr_matrix(native.reshape(52,-1))
    bases = {w:corners(w,P)[:2] for w in (3,4)}
    seeds = list(range(FIRST_SEED+begin,FIRST_SEED+end))
    assignments = []
    for first,brackets,_ in points(native,seeds):
        assignments.append(((first%P).astype(float),[weighted_brackets(rule,brackets) for rule in rules]))
    groups = defaultdict(list)
    for i,rec in enumerate(bank["recipes"]):
        if "width" in rec:
            key = json.dumps({k:v for k,v in rec.items() if k not in ("join","arm","marked_arms")},sort_keys=True)
            groups[key].append(i)
    folder.mkdir(parents=True,exist_ok=True)
    pin = {"packet":sha256(raw).hexdigest(),"first_seed":FIRST_SEED,"prime":P,"projected":projected}
    entry = folder/"graph-inputs.json"
    if entry.exists() and json.loads(entry.read_bytes())!=pin:
        raise ValueError("Image graph checkpoint changed native data or resolution")
    if not entry.exists():
        entry.write_text(json.dumps(pin)+"\n")
    for n,ids in enumerate(groups.values()):
        if n<group_begin or group_end is not None and n>=group_end:
            continue
        recs = [bank["recipes"][i] for i in ids]
        for j,(x,directions) in enumerate(assignments,begin):
            path = folder/f"graph-{n:03d}-{j:02d}.npz"
            if path.exists():
                with np.load(path,allow_pickle=False) as saved:
                    if ids!=saved["rows"].tolist() or saved["values"].shape!=(len(ids),2,52):
                        raise ArithmeticError("Incomplete graph image checkpoint")
                continue
            halves = graph_halves(recs[0],x,bases,literal=False)
            values = np.zeros((len(ids),2,52),dtype=np.int64)
            for component,chosen in enumerate(directions):
                for columns,marked in chosen:
                    values[:,component] += parity*graph_values(recs,heights,x,marked,sparse,bases,parity,
                                                               flavour=columns,halves=halves,fast=True)
            halves.cache_clear()
            tmp = path.with_suffix(f".{os.getpid()}.writing.npz")
            np.savez_compressed(tmp,rows=np.array(ids),values=(values%P).astype(np.uint16))
            tmp.replace(path)
        if (n+1)%10==0:
            print(n+1,len(groups),begin,end,flush=True)
    print(bank["shape"],parity,"native graph rows",sum(map(len,groups.values())),flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--packet",type=Path,required=True)
    ap.add_argument("--checkpoint",type=Path,required=True)
    ap.add_argument("--begin",type=int,default=0)
    ap.add_argument("--end",type=int,default=46)
    ap.add_argument("--first-group",type=int,default=0)
    ap.add_argument("--end-group",type=int)
    ap.add_argument("--raw",action="store_true")
    args=ap.parse_args()
    if not 0<=args.begin<args.end<=46:
        ap.error("The common frame has 46 native quadruples")
    run(args.packet,args.checkpoint,args.begin,args.end,args.first_group,args.end_group,not args.raw)
