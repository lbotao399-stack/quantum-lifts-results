"""Evaluate third-jet images in the same two colour frames as the exterior images."""
import argparse
from collections import defaultdict
from hashlib import sha256
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from determinant_image import native_assignments
from image_flavour import third_coefficients
from trace_image import ActionPartition, label_array
from traces import P, generators
from covariants import FIRST_SEED, corners, graph_rows, spectator_block, tensor_columns


def trace_plans(rows, heights, rules):
    tail, spectators = rows[0]["traces"]
    signature = len(tail)+1, sorted(map(len,spectators))
    inserted = [sum(heights)]
    terms = []
    for rec in rows:
        tail, others = rec["traces"]
        # Tr([X,Y] A) = Tr(Y A X) - Tr(Y X A).
        terms.append([(tail+inserted,others,1),(inserted+tail,others,-1)])
    return [ActionPartition(terms,signature,*label_array(heights,rule)) if rule else None for rule in rules]


def graph_actions(rows, heights, rules, fields, operators, native, bases):
    spec = rows[0]
    width = spec["width"]
    joins = [(0,1,2)] if width == 3 else [(0,1,2,3),(0,2,1,3),(0,2,3,1)]
    positions = [joins.index(tuple(rec["join"]))*width+rec["arm"] for rec in rows]
    lower,upper = bases[width]
    by_columns = defaultdict(lambda: np.zeros((2,52,52),dtype=np.int64))
    for component,rule in enumerate(rules):
        for key,c in rule.items():
            by_columns[key[:-1]][component] += c*operators[key[-1][0]]
    values = np.zeros((len(rows),2,52),dtype=np.int64)
    for columns, maps in by_columns.items():
        if "spectator" in spec:
            all_rows = spectator_block(heights,spec["left"],spec["right"],spec["spectator"],spec["slots"],
                                       lower,upper,fields,native,flavour=columns)
        else:
            left = tensor_columns(lower,spec["left"],fields.transpose(0,2,1),columns)
            right = tensor_columns(upper,spec["right"],fields,columns)
            all_rows = graph_rows(left,right,width,native)
        colour = all_rows[positions]
        for k in (0,1):
            values[:,k] += colour @ (maps[k]%P)
    return values % P


def calculate(packet, folder, kind, start, end, projected=True):
    raw = packet.read_bytes()
    bank = json.loads(gzip.decompress(raw))
    shape, heights = bank["shape"], tuple(bank["heights"])
    rules = third_coefficients(shape,projected)
    direct = generators()
    sparse = csr_matrix(direct.reshape(52,-1))
    seeds = list(range(FIRST_SEED+start,FIRST_SEED+end))
    points = []
    for x,operators,_ in native_assignments(direct,seeds):
        if kind == "graphs":
            for field,op in zip(x,operators):
                if not np.array_equal(op.T @ direct.reshape(52,-1),(field@direct-direct@field).reshape(52,-1)):
                    raise ArithmeticError("Adjoint and defining commutators differ")
        points.append(((x%P).astype(float),operators))
    groups = defaultdict(list)
    for i,rec in enumerate(bank["recipes"]):
        if kind == "traces" and "traces" in rec:
            tail,spec = rec["traces"]
            groups[len(tail),tuple(map(len,spec))].append(i)
        elif kind == "graphs" and "width" in rec:
            key = {k:v for k,v in rec.items() if k not in ("join","arm")}
            groups[json.dumps(key,sort_keys=True)].append(i)
    chunks = [ids[j:j+32] for ids in groups.values() for j in range(0,len(ids),32)]
    bases = {w:corners(w,P)[:2] for w in (3,4)} if kind == "graphs" else {}
    folder.mkdir(parents=True,exist_ok=True)
    pin = {"packet":sha256(raw).hexdigest(),"seeds":seeds,"prime":P,"projected":projected}
    inputs = folder/f"{kind}-inputs.json"
    if inputs.exists() and json.loads(inputs.read_bytes()) != pin:
        raise ValueError("A third-jet image checkpoint refers to different inputs")
    inputs.write_text(json.dumps(pin)+"\n")
    for n,ids in enumerate(chunks):
        path = folder/f"{kind}-{n:04d}.npz"
        if path.exists():
            with np.load(path,allow_pickle=False) as old:
                if old["rows"].tolist()!=ids or old["values"].shape!=(len(ids),2,len(seeds),52):
                    raise ArithmeticError("Incomplete third-jet image checkpoint")
            continue
        recs = [bank["recipes"][i] for i in ids]
        data = np.zeros((len(ids),2,len(seeds),52),dtype=np.uint16)
        if kind == "traces":
            plans = trace_plans(recs,heights,rules)
            for j,(x,_) in enumerate(points):
                for k,plan in enumerate(plans):
                    if plan is not None:
                        data[:,k,j] = plan.evaluate(x,sparse)
        else:
            for j,(x,ops) in enumerate(points):
                data[:,:,j] = graph_actions(recs,heights,rules,x,ops,sparse,bases)
        tmp = path.with_suffix(".writing.npz")
        np.savez_compressed(tmp,rows=ids,values=data)
        tmp.replace(path)
        if (n+1)%10 == 0:
            print(kind,n+1,len(chunks),flush=True)
    print(shape,kind,sum(map(len,chunks)),len(seeds),flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--packet",type=Path,required=True)
    ap.add_argument("--checkpoint",type=Path,required=True)
    ap.add_argument("--kind",choices=("traces","graphs"),required=True)
    ap.add_argument("--start",type=int,default=0)
    ap.add_argument("--end",type=int,default=46)
    ap.add_argument("--raw",action="store_true")
    args = ap.parse_args()
    if not 0 <= args.start < args.end <= 46:
        ap.error("The complete middle frame contains 46 native points")
    calculate(args.packet,args.checkpoint,args.kind,args.start,args.end,not args.raw)
