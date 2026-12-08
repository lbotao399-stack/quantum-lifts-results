"""Evaluate the determinant-flavour two-jet image in the native middle space."""
import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import random

import numpy as np
from flint import nmod_mat
from scipy.sparse import csr_matrix

from traces import P, TraceGroup, generators
from graphs import graph_entries
from products import cochains, entries
from flavour import highest_two
from covariants import corners, tensor_columns
from jacobi import calculate
from verify import ADJOINT

HERE = Path(__file__).resolve().parent
PAIRS = tuple(combinations(range(4),2))
SEEDS = list(range(202612059103,202612059115))


def matrix(a):
    a = np.ascontiguousarray(a, dtype=np.uint16)
    m,n = a.shape
    return nmod_mat(m,n,memoryview(a.ravel()),P)


def native_assignments(native, seeds):
    raw = ADJOINT.read_bytes()
    if sha256(raw).hexdigest() != "73891f9975628604fa96c5049cb56f9cb77252f8e68bd48e8f60692f89b012e6":
        raise ValueError("Wrong native adjoint")
    adj = np.zeros((52,52,52), dtype=np.int64)
    for i, components in enumerate(json.loads(gzip.decompress(raw))["scientific"]["matrices"]):
        for out, inp, num, den in components:
            if den != 1:
                raise ArithmeticError("Wrong adjoint denominator")
            adj[i,out,inp] = num
    for seed in seeds:
        rng = random.Random(seed)
        coords = np.array([[rng.randrange(-3,4) for _ in range(52)] for _ in range(4)])
        fields = (coords @ native.reshape(52,-1)).reshape(4,26,26)
        operators = (coords @ adj.reshape(52,-1)).reshape(4,52,52)
        yield fields, operators, coords


def points(native, seeds=SEEDS):
    table = []
    for fields, operators, coords in native_assignments(native,seeds):
        coeffs = np.stack([operators[i] @ coords[j] for i,j in PAIRS])
        actual = np.stack([fields[i] @ fields[j] - fields[j] @ fields[i] for i,j in PAIRS])
        if not np.array_equal((coeffs @ native.reshape(52,-1)).reshape(6,26,26),actual):
            raise ArithmeticError("The six independent bracket calculations disagree")
        table.append((fields,actual,coeffs))
    return table


def signed_pairs():
    rule = highest_two((3,3,3,1),-1)
    top = [[0,1,2,3],[0,1,2],[0,1,2]]
    result = []
    for c,(p,q),columns in rule["terms"]:
        if list(map(list,columns)) != top or set(p)&set(q) or set(p+q)!=set(range(4)):
            raise ArithmeticError("The determinant-flavour coupling has changed")
        literal_sign = (-1)**sum(a>b for i,a in enumerate(p+q) for b in (p+q)[i+1:])
        if c != literal_sign:
            raise ArithmeticError("The oriented pair coefficient has the wrong sign")
        # The second argument of the open bank is fixed. Moving the bracket there
        # changes sign because the colour covariant is alternating.
        result.append((PAIRS.index(tuple(p)),PAIRS.index(tuple(q)),-2*c))
    if len(result)!=6:
        raise ArithmeticError("Incomplete determinant coupling")
    return result


def graph_primary(records, heights, x, brackets, coeffs, sparse, bases):
    spec = records[0]
    w = spec["width"]
    low,up = bases[w]
    x = x.astype(float) % P
    kind = spec.get("product")
    if kind:
        all_rec = cochains(kind,w,spec["left"],spec["right"],spec["slots"],spec.get("bridge_arm"))
        index = {(tuple(r["join"]),r.get("arm"),tuple(r.get("marked_arms",()))):j for j,r in enumerate(all_rec)}
        ids = [index[tuple(r["join"]),r.get("arm"),tuple(r.get("marked_arms",()))] for r in records]
        return [entries(all_rec,heights,low,up,x,t%P,c,sparse,-1)[ids] for t,c in zip(brackets,coeffs)]
    joins = list(dict.fromkeys(tuple(rec["join"]) for rec in records))
    placements = list(combinations_with_replacement(range(w),2))
    ids = [joins.index(tuple(r["join"]))*len(placements)+placements.index(tuple(r["marked_arms"])) for r in records]
    left = tensor_columns(low,spec["left"],x.transpose(0,2,1))
    right = tensor_columns(up,spec["right"],x)
    return [graph_entries(left,right,t.astype(float)%P,sparse,-1,joins,placements)[ids] for t in brackets]


def collect(packet, out, folder, independent):
    data = json.loads(gzip.decompress(packet.read_bytes()))
    if (data["shape"],data["exchange"],len(data["recipes"])) != ("3331",-1,649):
        raise ValueError("The calculation requires the complete determinant-flavour source")
    native = generators()
    sparse = csr_matrix(native.reshape(52,-1))
    samples = points(native)
    signed = signed_pairs()
    heights = tuple(data["heights"])
    groups = defaultdict(list)
    for i,rec in enumerate(data["recipes"]):
        if "arms" in rec:
            key = (rec["same_trace"],tuple(map(len,rec["arms"])),tuple(map(len,rec["spectators"])))
        else:
            key = json.dumps({k:v for k,v in rec.items() if k not in ("join","arm","marked_arms")},sort_keys=True)
        groups[key].append(i)
    if independent:
        from verify_two import OrderedTraces, graph_values, inputs, sign
        from itertools import permutations, product
        from math import prod
        others,bases = inputs()
        if not np.array_equal(others,native):
            raise ArithmeticError("Independent generator order differs")
        flags = list(product(*(permutations(range(h)) for h in heights)))
        labels = np.array([sum(v,()) for v in flags],dtype=np.uint32).T
        signs = np.array([prod(sign(p) for p in v) for v in flags],dtype=np.int64)
        bases = {w:(a.astype(float),b.astype(float)) for w,(a,b) in bases.items()}
    else:
        bases = {w:corners(w,P)[:2] for w in (3,4)}
    folder.mkdir(parents=True,exist_ok=True)
    pin = {"packet":sha256(packet.read_bytes()).hexdigest(),"independent":independent,"seeds":SEEDS}
    marker = folder/"inputs.json"
    if marker.exists() and json.loads(marker.read_bytes())!=pin:
        raise ValueError("Checkpoint inputs changed")
    marker.write_text(json.dumps(pin)+"\n")
    image = np.zeros((649,len(SEEDS),6,52),dtype=np.uint16)
    for index,ids in enumerate(groups.values()):
        path = folder/f"group-{index:03d}.npz"
        if path.exists():
            with np.load(path,allow_pickle=False) as prev:
                if prev["ids"].tolist()!=ids:
                    raise ArithmeticError("Group rows changed")
                image[ids] = prev["entries"]
            continue
        recs = [data["recipes"][i] for i in ids]
        trace = "arms" in recs[0]
        if trace:
            plan = OrderedTraces(recs,labels,signs) if independent else TraceGroup(recs,heights,-1)
        for n,(x,bs,cs) in enumerate(samples):
            if trace and independent:
                fixed = [plan.values(x,t,sparse,-1) for t in bs]
            elif trace:
                fixed = [plan.evaluate(x%P,t%P,c,sparse) for t,c in zip(bs,cs)]
            elif independent:
                fixed = [graph_values(recs,heights,x,t,sparse,bases,-1) for t in bs]
            else:
                fixed = graph_primary(recs,heights,x,bs,cs,sparse,bases)
            for p,q,c in signed:
                image[ids,n,q] = c*fixed[p] % P
        temp = path.with_suffix(".writing.npz")
        np.savez_compressed(temp,ids=np.array(ids),entries=image[ids])
        temp.replace(path)
        if (index+1)%20==0:
            print(index+1,len(groups),flush=True)
    out.write_bytes(gzip.compress(image.astype("<u2").tobytes(),mtime=0))
    print(sha256(out.read_bytes()).hexdigest(),flush=True)


def ranks(path):
    raw = gzip.decompress(path.read_bytes())
    all_rows = np.frombuffer(raw,dtype="<u2").reshape(649,len(SEEDS),312)
    quotient = []
    jacobi_dimensions = []
    for j,seed in enumerate(SEEDS):
        data = calculate(seed)
        native = np.array(data["native_matrix"],dtype=np.int64)
        null, dim = matrix(native%P).nullspace()
        if dim!=104:
            raise ArithmeticError("The third-jet Jacobi matrix lost rank at an evaluation point")
        basis = np.asarray(null.tolist(),dtype=np.int64)[:,:dim]
        if np.any(native @ basis % P) or matrix(basis).rank()!=104:
            raise ArithmeticError("Invalid annihilator of all third-jet images")
        quotient.append(all_rows[:,j].astype(np.int64) @ basis % P)
        jacobi_dimensions.append(312-dim)
    def witness(table):
        table = np.asarray(table,dtype=np.uint16)
        echelon,rank = matrix(table.T).rref()
        rows = [next(j for j in range(echelon.ncols()) if echelon[i,j]) for i in range(rank)]
        echelon,check = matrix(table[rows]).rref()
        if check!=rank:
            raise ArithmeticError("Input row selection lost rank")
        cols = [next(j for j in range(echelon.ncols()) if echelon[i,j]) for i in range(rank)]
        det = int(matrix(table[np.ix_(rows,cols)]).det())
        if not det:
            raise ArithmeticError("Selected native minor vanishes")
        return {"rank":rank,"rows":rows,"columns":cols,"determinant":det}
    return {"data_sha256":sha256(raw).hexdigest(),"source_dimension":649,"points":SEEDS,
            "jacobi_ranks":jacobi_dimensions,"entries":int(all_rows.size),
            "image":witness(all_rows.reshape(649,-1)),"modulo_third":witness(np.concatenate(quotient,axis=1))}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd",required=True)
    evaluation = sub.add_parser("evaluate")
    evaluation.add_argument("--packet",type=Path,required=True)
    evaluation.add_argument("--checkpoint",type=Path,required=True)
    evaluation.add_argument("--out",type=Path,required=True)
    evaluation.add_argument("--independent",action="store_true")
    certify = sub.add_parser("rank")
    certify.add_argument("--input",type=Path,required=True)
    certify.add_argument("--out",type=Path,required=True)
    args = ap.parse_args()
    if args.cmd=="evaluate":
        collect(args.packet,args.out,args.checkpoint,args.independent)
    else:
        result = ranks(args.input)
        args.out.write_text(json.dumps(result,separators=(",",":"))+"\n")
        print([(result[k]["rank"],result[k]["determinant"]) for k in ("image","modulo_third")])
