"""Evaluate every two-marked source and its graded differential on an integral assignment."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import random

import numpy as np
from scipy.sparse import csr_matrix

from determinant_image import PAIRS
from image_flavour import exterior_coefficients
from native_action import bracket, components, inner, magnitude, times
from trace_image import label_array, plans
from middle_action import side, sparse_axis
from literal_graphs import flags_with_holes
from literal_traces import ForwardWords, exact_dots, exact_sum

SEED = 202612059106
# At the test point the six first ordered marks are these original first jets.
FIRST_MARK = (0,2,1,3,0,2)


def assignment(native):
    rng = random.Random(SEED)
    coords = np.zeros((5,52),dtype=np.int64)
    for row in coords:
        for j in rng.sample(range(52),14):
            row[j] = rng.choice((-1,1))
    values = (coords @ native.reshape(52,-1)).reshape(5,26,26)
    return values[:4], values[4], coords


def chosen_rule(bank):
    raw = exterior_coefficients(bank["shape"],bank["exchange"],False)
    k = 0 if raw[0] else 1
    return k,raw[k]


def trace_scalar(plan, fields, marked):
    if plan.empty:
        return np.zeros(plan.matrix.shape[0],dtype=object)
    opened = plan.opened.words
    closed = plan.closed.words if plan.closed else np.array([],dtype=np.uint32)
    # The packed trace partition puts the first letter in the high digits.
    # ForwardWords expects the first matrix in the low digits of each word.
    def low_digits_first(codes):
        out = np.ones_like(codes)
        rest = codes.copy()
        while np.any(rest>1):
            active = rest>1
            out[active] = (out[active]<<2) | (rest[active]&3)
            rest[active] >>= 2
        return out
    words = ForwardWords(low_digits_first(closed),low_digits_first(opened))
    halves = words.halves(fields)
    values = []
    for kind,codes in enumerate((closed,opened)):
        entries = np.zeros(len(codes),dtype=object)
        for ids,n,m,ls,rs in words.splits[kind]:
            for i in range(0,len(ids),160):
                at = slice(i,i+160)
                a,b = halves[n][ls[at]],halves[m][rs[at]]
                if kind == 1:
                    if 26*magnitude(marked)*magnitude(a) >= 2**53:
                        raise ArithmeticError("The exact marked trace exceeds the test-point bound")
                    a = marked.astype(float) @ a
                entries[ids[at]] = exact_dots(a,b)
        values.append(entries)
    weights = values[1][plan.tail_ids]
    for idx in plan.factor_ids:
        weights = weights * values[0][idx]
    return exact_sum(plan.matrix,weights)


def trace_actions(rows, bank, rule, fields, marked):
    src = Counter()
    for term,c in rule.items():
        src[term[:-1]+((FIRST_MARK[PAIRS.index(term[-1])],),)] += c
    result = []
    for terms,inserted in (({k:v for k,v in src.items() if v},(([10],1),)),
                           (rule,(([10,11],1),([11,10],-1)))):
        labels = label_array(tuple(bank["heights"]),terms)
        compiled = plans(rows,bank["exchange"],labels,inserted)
        result.append(sum(trace_scalar(plan,fields,marked) for plan in compiled))
    return result


def graph_actions(rows, bank, rule, fields, marked, base):
    rec = rows[0]
    heights,slots = tuple(bank["heights"]),tuple(rec.get("slots",()))
    low,up,denominator = base[rec["width"]]
    mode = rec.get("product","")
    parity = bank["exchange"]
    axes = [[csr_matrix(mat) for mat in mats] for mats in (fields.transpose(0,2,1),fields)]
    norms = [[int(abs(mat).sum(axis=1).max()) for mat in mats] for mats in axes]
    @lru_cache(maxsize=10)
    def half(i, chosen):
        return side((low,up)[i],rec[("left","right")[i]],axes[i],norms[i],dict(chosen))

    totals = [[0]*len(rows) for _ in range(2)]
    all_brackets = [bracket(fields[i],fields[j]) for i,j in PAIRS]
    for key,coefficient in rule.items():
        columns,p = key[:-1],PAIRS.index(key[-1])
        operators = [fields[FIRST_MARK[p]],all_brackets[p],marked,*fields]
        sparse = [csr_matrix(mat) for mat in operators]
        bounds = [int(abs(mat).sum(axis=1).max()) for mat in sparse]
        for fixed,rest,phase in flags_with_holes(heights,slots):
            selected = [columns[i][j] for i,j in zip(slots,fixed)]
            labels = [tuple(col[j] for j in part) for col,part in zip(columns,rest)]
            l,r = (half(i,tuple((col,labels[col]) for col,arms in rec[name] if arms))
                   for i,name in enumerate(("left","right")))
            @lru_cache(maxsize=8)
            def moved(ops):
                if not ops:
                    return r
                arm,which = ops[0]
                return sparse_axis(moved(ops[1:]),sparse[which],bounds[which],arm)
            for j,row in enumerate(rows):
                left = l.transpose(row["join"])
                def pair(u,v):
                    if mode == "test":
                        return inner(operators[u].T,fields[selected[0]]) * inner(left,moved(((row["arm"],v),)))
                    if mode == "separated":
                        return (inner(left,r)*inner(operators[u].T,fields[selected[0]])
                                *inner(operators[v].T,fields[selected[1]]))
                    if mode in ("pair","pair1","pair2"):
                        a = fields[selected[0]] if selected else np.eye(26,dtype=np.int64)
                        b = fields[selected[1]] if len(selected)>1 else np.eye(26,dtype=np.int64)
                        return inner(left,r) * inner(times(operators[u],a).T,times(operators[v],b))
                    a,b = row["marked_arms"]
                    between = ((row["bridge_arm"],3+selected[0]),) if mode=="bridge" else ()
                    scale = inner(fields[selected[0]].T,fields[selected[1]]) if mode=="gram" else 1
                    return scale * inner(left,moved(((a,u),)+between+((b,v),)))
                for i in (0,1):
                    totals[i][j] += coefficient*phase*(pair(i,2)+parity*pair(2,i))
            moved.cache_clear()
    half.cache_clear()
    return [[Fraction(x,denominator) for x in vec] for vec in totals]


def evaluate(packet, kind, checkpoint):
    raw = packet.read_bytes()
    bank = json.loads(gzip.decompress(raw))
    component,rule = chosen_rule(bank)
    native,base = components()
    fields,marked,_ = assignment(native)
    groups = defaultdict(list)
    for i,rec in enumerate(bank["recipes"]):
        if kind=="traces" and "arms" in rec:
            key = rec["same_trace"],tuple(map(len,rec["arms"])),tuple(map(len,rec["spectators"]))
        elif kind=="graphs" and "width" in rec:
            key = json.dumps({k:v for k,v in rec.items() if k not in ("arm","marked_arms","join")},sort_keys=True)
        else:
            continue
        groups[key].append(i)
    chunks = [ids[j:j+24] for ids in groups.values() for j in range(0,len(ids),24)]
    pin = {"packet":sha256(raw).hexdigest(),"kind":kind,"seed":SEED,"residual":((2,3),(1,2))[component]}
    pin = json.loads(json.dumps(pin))
    record = json.loads(checkpoint.read_bytes()) if checkpoint.exists() else {**pin,"groups":0,"values":{}}
    if any(record[k]!=v for k,v in pin.items()):
        raise ValueError("The exact exterior evaluation checkpoint changed")
    for n,ids in enumerate(chunks[record["groups"]:],record["groups"]):
        rows = [bank["recipes"][i] for i in ids]
        values = (trace_actions(rows,bank,rule,fields,marked) if kind=="traces"
                  else graph_actions(rows,bank,rule,fields,marked,base))
        for i,src,img in zip(ids,*values,strict=True):
            record["values"][str(i)] = [str(src),str(img)]
        record["groups"] = n+1
        tmp = checkpoint.with_suffix(".writing")
        tmp.write_text(json.dumps(record,separators=(",",":"))+"\n")
        tmp.replace(checkpoint)
        if (n+1)%20==0:
            print(kind,n+1,len(chunks),flush=True)
    print(bank["shape"],bank["exchange"],kind,len(record["values"]),flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--packet",type=Path,required=True)
    ap.add_argument("--kind",choices=("traces","graphs"),required=True)
    ap.add_argument("--checkpoint",type=Path,required=True)
    args=ap.parse_args()
    evaluate(args.packet,args.kind,args.checkpoint)
