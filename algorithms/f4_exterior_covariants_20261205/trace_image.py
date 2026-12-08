"""Expand a graded two-marked trace differential into ordinary single-marked trace words."""
import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from image_flavour import exterior_coefficients
from traces import P
from covariants import FIRST_SEED, TraceGroup, assignment, flags, generators, raw_code, trace_product

MARKS = ((2,3),(1,2))


def label_array(heights, terms):
    base, phases = flags(heights)
    labels, signs = [], []
    for term,c in terms.items():
        columns, inserted = term[:-1], term[-1]
        transformed = np.empty((len(base)+len(inserted),base.shape[1]),dtype=np.uint32)
        at = 0
        for h,col in zip(heights,columns):
            transformed[at:at+h] = np.asarray(col,dtype=np.uint32)[base[at:at+h]]
            at += h
        transformed[at:] = np.asarray(inserted,dtype=np.uint32)[:,None]
        labels.append(transformed)
        signs.append(c*phases)
    return (np.concatenate(labels,axis=1),np.concatenate(signs)) if signs else None


def marked_placements(recipe, exchange, insertions):
    a,b = recipe["arms"]
    closed = recipe["spectators"]
    for inserted,phase in insertions:
        if recipe["same_trace"]:
            yield b+inserted+a, closed, phase
            yield a+inserted+b, closed, phase*exchange
        else:
            yield b, [inserted+a,*closed],phase
            yield a, [inserted+b,*closed],phase*exchange


def packed_terms(items, labels, signs):
    codes, weights = [], []
    for tail,others,factor in items:
        direct = raw_code(tail,labels)
        reverse = raw_code(tail[::-1],labels)
        phase = signs * factor
        if (len(tail)+1)%2:
            phase *= np.sign(reverse.astype(np.int32)-direct.astype(np.int32))
        keys, coeffs = trace_product(others,labels,phase,np.minimum(direct,reverse))
        codes.append(keys)
        weights.append(coeffs)
    ids, mapping = np.unique(np.concatenate(codes),return_inverse=True)
    sums = np.zeros(len(ids),dtype=np.int32)
    np.add.at(sums,mapping,np.concatenate(weights))
    return ids[sums!=0],sums[sums!=0]


class ActionPartition(TraceGroup):
    def __init__(self, items, signature, labels, signs):
        terms = [packed_terms(row,labels,signs) for row in items]
        self.set_terms(terms,*signature)


def plans(recipes, exchange, label_data, insertions=(([10,11],1),([11,10],-1))):
    groups = defaultdict(list)
    for rec in recipes:
        by_signature = defaultdict(list)
        for tail,spectators,sign in marked_placements(rec,exchange,insertions):
            if tail:
                by_signature[len(tail),tuple(sorted(map(len,spectators)))].append((tail,spectators,sign))
        for k,items in by_signature.items():
            groups[k].append(items)
    return [ActionPartition(rows,k,*label_data) for k,rows in groups.items()]


def calculate(packet, folder, seeds, projected=False, raw_checkpoint=None):
    raw = packet.read_bytes()
    data = json.loads(gzip.decompress(raw))
    direct = generators()
    native = csr_matrix(direct.reshape(52,-1))
    points = [(assignment(s,direct) % P).astype(float) for s in seeds]
    heights = tuple(data["heights"])
    raw_terms = exterior_coefficients(data["shape"],data["exchange"],False)
    terms = exterior_coefficients(data["shape"],data["exchange"],projected)
    labels = [label_array(heights,t) for t in terms]
    groups = defaultdict(list)
    for i,rec in enumerate(data["recipes"]):
        if "arms" in rec:
            groups[rec["same_trace"],tuple(map(len,rec["arms"])),tuple(map(len,rec["spectators"]))].append(i)
    folder.mkdir(parents=True,exist_ok=True)
    pin = {"source_packet":sha256(raw).hexdigest(),"seeds":seeds,"marks":list(map(list,MARKS)),"prime":P}
    if raw_checkpoint is not None:
        if not projected or json.loads((raw_checkpoint/"inputs.json").read_bytes()) != pin:
            raise ValueError("Raw reuse requires the same source, points and unprojected coordinates")
    if projected:
        pin["projected"] = True
    reg = folder/"inputs.json"
    if reg.exists() and json.loads(reg.read_bytes())!=pin:
        raise ValueError("Different native input or image frame")
    reg.write_text(json.dumps(pin)+"\n")
    chunks = [ids[j:j+32] for ids in groups.values() for j in range(0,len(ids),32)]
    for index,ids in enumerate(chunks):
        dest = folder/f"trace-{index:04d}.npz"
        if dest.exists():
            with np.load(dest,allow_pickle=False) as prev:
                if prev["rows"].tolist() != ids or prev["values"].shape != (len(ids),2,len(seeds),52):
                    raise ArithmeticError("Incomplete trace image checkpoint")
            continue
        rows = [data["recipes"][i] for i in ids]
        result = np.zeros((len(rows),2,len(seeds),52),dtype=np.uint16)
        cached = None
        if raw_checkpoint is not None and (raw_checkpoint/dest.name).exists():
            with np.load(raw_checkpoint/dest.name,allow_pickle=False) as old:
                if old["rows"].tolist() != ids or old["values"].shape != result.shape:
                    raise ArithmeticError("Incompatible raw trace rows")
                cached = old["values"]
        for k,table in enumerate(labels):
            if table is None:
                continue
            if cached is not None:
                scale = 1 if k == 0 else 4
                if terms[k] == {key:scale*c for key,c in raw_terms[k].items()}:
                    result[:,k] = (scale*cached[:,k].astype(np.int32)) % P
                    continue
            source_plans = plans(rows,data["exchange"],table)
            for j,x in enumerate(points):
                result[:,k,j] = sum(plan.evaluate(x,native) for plan in source_plans) % P
        tmp = dest.with_suffix(".writing.npz")
        np.savez_compressed(tmp,rows=np.array(ids),values=result)
        tmp.replace(dest)
        if (index+1)%10==0:
            print(index+1,len(chunks),flush=True)
    print("rows",sum(map(len,chunks)),"seeds",len(seeds),flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--packet",type=Path,required=True)
    ap.add_argument("--checkpoint",type=Path,required=True)
    ap.add_argument("--start",type=int,default=FIRST_SEED)
    ap.add_argument("--points",type=int,default=46)
    ap.add_argument("--projected",action="store_true",help="Use the two highest middle colour coefficients")
    ap.add_argument("--raw-checkpoint",type=Path,help="Reuse matching raw coefficients for the resolved frame")
    args=ap.parse_args()
    if args.points<1:
        ap.error("At least one native assignment is required")
    calculate(args.packet,args.checkpoint,list(range(args.start,args.start+args.points)),args.projected,args.raw_checkpoint)
