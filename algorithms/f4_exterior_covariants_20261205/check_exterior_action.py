"""Test the exact two-jet evaluations by direct substitution in the open colour tensors."""
import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from determinant_image import PAIRS
from exterior_action import FIRST_MARK, SEED, assignment
from flavour import highest_two
from trace_image import label_array
from traces import P, TraceGroup
from verify_two import graph_halves, graph_values, inputs
from verify import ADJOINT


def directions():
    native,bases = inputs()
    _,_,coord = assignment(native)
    fields = np.stack([sum(int(k)*v for k,v in zip(row,native)) for row in coord[:4]])
    raw = ADJOINT.read_bytes()
    if sha256(raw).hexdigest() != "73891f9975628604fa96c5049cb56f9cb77252f8e68bd48e8f60692f89b012e6":
        raise ValueError("The native adjoint data changed")
    structure = np.zeros((52,52,52),dtype=np.int64)
    for i,entries in enumerate(json.loads(gzip.decompress(raw))["scientific"]["matrices"]):
        for out,j,n,d in entries:
            if d!=1:
                raise ArithmeticError("Nonintegral native bracket")
            structure[i,out,j]=n
    adj = (coord[:4] @ structure.reshape(52,-1)).reshape(4,52,52)
    coeff = np.stack([adj[i] @ coord[j] for i,j in PAIRS])
    changed = (coeff @ native.reshape(52,-1)).reshape(6,26,26)
    if any(np.any(changed[p] != fields[i]@fields[j]-fields[j]@fields[i]) for p,(i,j) in enumerate(PAIRS)):
        raise ArithmeticError("The original colour bracket failed")
    fixed = [(fields[list(FIRST_MARK)]%P,coord[list(FIRST_MARK)]%P),(changed%P,coeff%P)]
    bases = {w:(a.astype(float),b.astype(float)) for w,(a,b) in bases.items()}
    return (fields%P).astype(float),fixed,coord[4],csr_matrix(native.reshape(52,-1)),bases


def calculate(packet, kind, checkpoint):
    raw = packet.read_bytes()
    bank = json.loads(gzip.decompress(raw))
    parity,heights = bank["exchange"], tuple(bank["heights"])
    fields,fixed,remaining,native,bases = directions()
    couplings = highest_two(tuple(map(int,bank["shape"])),parity)["terms"]
    residual = (2,3) if any(tuple(pair[1])==(2,3) for _,pair,_ in couplings) else (1,2)
    by_pair = defaultdict(dict)
    for c,(p,q),columns in couplings:
        if tuple(q)==residual:
            key=tuple(map(tuple,columns))+(tuple(p),)
            by_pair[PAIRS.index(tuple(p))][key]=2*c
    labels = {p:label_array(heights,terms) for p,terms in by_pair.items()} if kind=="traces" else {}
    groups = defaultdict(list)
    for i,rec in enumerate(bank["recipes"]):
        if kind=="traces" and "arms" in rec:
            key=rec["same_trace"],tuple(map(len,rec["arms"])),tuple(map(len,rec["spectators"]))
        elif kind=="graphs" and "width" in rec:
            key=json.dumps({k:v for k,v in rec.items() if k not in ("arm","marked_arms","join")},sort_keys=True)
        else:
            continue
        groups[key].append(i)
    batches=[ids[j:j+24] for ids in groups.values() for j in range(0,len(ids),24)]
    pin={"packet":sha256(raw).hexdigest(),"kind":kind,"seed":SEED,"residual":list(residual)}
    state=json.loads(checkpoint.read_bytes()) if checkpoint.exists() else {**pin,"groups":0,"values":{}}
    if any(state[k]!=v for k,v in pin.items()):
        raise ValueError("Changed modular exterior action checkpoint")
    for i,ids in enumerate(batches[state["groups"]:],state["groups"]):
        recs=[bank["recipes"][j] for j in ids]
        total=np.zeros((2,len(ids)),dtype=np.int64)
        halves=graph_halves(recs[0],fields,bases) if kind=="graphs" else None
        for p,terms in by_pair.items():
            if kind=="traces":
                plan=TraceGroup(recs,heights,parity,labels[p])
                for j,(mats,cols) in enumerate(fixed):
                    total[j] += plan.evaluate(fields,mats[p],cols[p],native) @ remaining
            else:
                for key,c in terms.items():
                    for j,(mats,_) in enumerate(fixed):
                        open_values=graph_values(recs,heights,fields,mats[p],native,bases,parity,
                                                 flavour=key[:-1],halves=halves)
                        total[j] += c*(open_values @ remaining)
        if halves is not None:
            halves.cache_clear()
        # The fixed variable in this evaluator is second in the source colour tensor.
        total=parity*total%P
        for j,pair in zip(ids,total.T.tolist(),strict=True):
            state["values"][str(j)]=pair
        state["groups"]=i+1
        tmp=checkpoint.with_suffix(".writing")
        tmp.write_text(json.dumps(state,separators=(",",":"))+"\n")
        tmp.replace(checkpoint)
        if (i+1)%30==0:
            print(kind,i+1,len(batches),flush=True)
    print(bank["shape"],parity,kind,len(state["values"]),flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--packet",type=Path,required=True)
    ap.add_argument("--kind",choices=("traces","graphs"),required=True)
    ap.add_argument("--checkpoint",type=Path,required=True)
    args=ap.parse_args()
    calculate(args.packet,args.kind,args.checkpoint)
