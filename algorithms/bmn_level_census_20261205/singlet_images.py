"""Evaluate the native differential on integral flavour-singlet source polynomials."""
import argparse
from collections import Counter
from copy import copy
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.sparse import csr_matrix

from compressed_images import compiled, make_frame, probes, setup
from modular_minors import determinant
from panel_minor import panel_minor
from review_compressed import literal_trace_evaluator
from singlet_contractions import check_invariance, contractions, source_groups, trace_expression


def expression_batches(rows, size=32):
    for i in range(0, len(rows), size):
        part = rows[i:i+size]
        words = sorted({w for _, expr in part for w in expr})
        if not words:
            continue
        positions = {w: j for j, w in enumerate(words)}
        ii, jj, cc = [], [], []
        for j, (_, expr) in enumerate(part):
            for word, coefficient in expr.items():
                ii.append(j)
                jj.append(positions[word])
                cc.append(coefficient % 251)
        matrix = csr_matrix((cc, (ii, jj)), shape=(len(part), len(words)), dtype=np.int64)
        yield np.array([j for j, _ in part]), words, matrix


def expand_sources(recipes, spin, weight=None):
    from fortuity.bmn.words import Q_expr, charges_of_content, content
    from invariants import canon
    output = []
    by_layout = {}
    for i,(raw, number) in enumerate(recipes):
        layout = tuple(tuple(trace) for trace in raw)
        by_layout.setdefault(layout, []).append((i, number))
    for layout, chosen in by_layout.items():
        fields = [t for trace in layout for t in trace]
        tensors = contractions(fields.count(0),fields.count(1),fields.count(2),251,weight)
        if any(n < 0 or n >= len(tensors) for _, n in chosen) or len(set(chosen)) != len(chosen):
            raise ValueError("Unknown integral singlet contraction")
        exprs = trace_expression(layout, [tensors[n] for _, n in chosen])
        for (i, _), expr in zip(chosen, exprs):
            charge=(spin,*(weight or (5,5,5)))
            if not expr or any(charges_of_content(content(w)) != charge for w in expr):
                raise ArithmeticError("Invalid flavour charge")
            check_invariance(expr,singlet=charge[1:]==(5,5,5))
            variation = Q_expr(expr)
            if Q_expr(variation):
                raise ArithmeticError("The integral differential does not square to zero")
            reduced = Counter()
            for word, coefficient in variation.items():
                sign, canonical = canon((), word)
                if sign:
                    reduced[canonical[1]] += sign*coefficient
            output.append((i, fields.count(1), {w:c for w,c in reduced.items() if c}))
    return sorted(output)


def evaluate(group, prime, width, rows, table, classes, libraries, symbolic=False):
    from fortuity.bmn.words import content
    joint = np.zeros((len(rows), width), dtype=np.uint16)
    offset = total = controls = 0
    for spec in table:
        degree, k = spec["degree"], spec["k"]
        frame = make_frame(classes, group, degree, spec["points"], k, spec["seed"], prime)
        rng = np.random.Generator(np.random.PCG64(spec["seed"]+117))
        keep = spec["keep"]
        if not 0 < keep <= min(frame.ncols, width):
            raise ValueError("Invalid singlet probe")
        destination = (offset+rng.permutation(keep)) % width
        offset += keep
        current = [(i, expr) for i, src, expr in rows if src is None or abs(src-degree)==1]
        if symbolic:
            current = [(i, {w:c for w,c in expr.items() if sum(content(w)[3:6])==degree}) for i,expr in current]
        batches = list(expression_batches(current))
        for start in range(0,frame.P,24):
            stop = min(start+24,frame.P)
            part = copy(frame)
            part.P = stop-start
            part.ncols = part.P * frame.cpp
            part.L = {l:(odd,arr[start:stop]) for l,(odd,arr) in frame.L.items()}
            native = literal_trace_evaluator(part,group,libraries) if symbolic else compiled(libraries,group,prime,part,degree)
            cols = destination[start*frame.cpp:stop*frame.cpp]
            for indices, words, matrix in batches:
                projected = np.zeros((len(indices),len(cols)), dtype=np.int64)
                for first in range(0,len(words),480):
                    last = min(first+480,len(words))
                    values = native(words[first:last])
                    if symbolic and start==0:
                        check = part.eval_words([words[first]], dtype=np.int64)
                        if not np.array_equal(check[0], values[0]):
                            raise ArithmeticError("Independent exterior trace control failed")
                        controls += check.size
                    projected += matrix[:, first:last] @ values[:, :len(cols)]
                    total += values.size
                where=np.ix_(indices,cols)
                joint[where]=(joint[where]+projected)%prime
        print(group, degree, total, flush=True)
    return joint,total,controls


def select_sources(spin,weight,dimensions,factor,seed):
    selected,seen={},Counter()
    generator=np.random.Generator(np.random.PCG64(seed))
    for degree,layout,family in source_groups(spin,251,weight):
        part=selected.setdefault(degree,[])
        limit=factor*dimensions.get(degree,0)+32 if factor else None
        for number,expr in family:
            index=seen[degree]
            seen[degree]+=1
            if limit is None or len(part)<limit:
                part.append((index,(layout,number),expr))
            else:
                position=int(generator.integers(index+1))
                if position<limit:
                    part[position]=(index,(layout,number),expr)
    recipes,rows=[],[]
    for degree,part in sorted(selected.items()):
        for _,recipe,expr in sorted(part,key=lambda r:r[0]):
            recipes.append(recipe)
            rows.append((len(rows),degree,expr))
    return recipes,rows,sum(seen.values())


def run(repository, libraries, data, group, spin, width, seed, weight=None, factor=None, shared_traces=False):
    classes = setup(repository)
    with ZipFile(data/f"{group}.zip") as archive:
        chars=json.loads(archive.read("characters.json"))
    highest=list(weight or (5,5,5))
    column, = [c for c in chars["columns"] if c["weight"]==highest]
    def fermions(s):
        return {int(d):v for d,v in column["blocks"][s]["by_fermions"].items()}
    table=probes(fermions(spin-1),fermions(spin),width,seed)
    recipes,rows,generated=select_sources(spin,weight,fermions(spin),factor,seed)
    evaluator = evaluate
    if shared_traces:
        from shared_trace_evaluation import evaluate as evaluator
    joint,total,_=evaluator(group,251,width,rows,table,classes,libraries)
    selected,cols,det=panel_minor(joint,251)
    record=dict(group=group,level=30,highest_weight=highest,spin=spin,prime=251,width=width,
                seed=seed,probes=table,examined_sources=len(rows),native_evaluations=total,
                witnesses=[recipes[i] for i in selected],evaluation_columns=cols,determinant=det,
                rank_lower=len(selected),evaluation_sha256=sha256(joint[selected].astype("<u2").tobytes()).hexdigest())
    if weight is not None:
        record["construction"]="highest_tensor_product"
    if factor is not None:
        record.update(source_factor=factor,generated_sources=generated)
    if shared_traces:
        record["shared_traces"] = True
    return record


def review(repository,libraries,data,packet,previous=None,*,rank_only=False,shared_traces=False):
    classes=setup(repository)
    group,spin,prime=packet["group"],packet["spin"],packet["prime"]
    highest=packet["highest_weight"]
    construction=packet.get("construction","singlet")
    if (packet["level"]!=30 or prime!=251 or not 1<=spin<=9 or len(highest)!=3
            or min(highest)<0 or sum(highest)!=15 or sorted(highest,reverse=True)!=highest
            or construction not in ("singlet","highest_tensor_product")
            or (construction=="singlet" and highest!=[5,5,5])):
        raise ValueError("Unsupported flavour packet")
    recipes=packet["witnesses"]
    if len({json.dumps(recipe) for recipe in recipes})!=len(recipes):
        raise ValueError("Repeated singlet source")
    rows=expand_sources(recipes,spin,highest if construction=="highest_tensor_product" else None)
    evaluator = evaluate
    if shared_traces or packet.get("shared_traces"):
        from shared_trace_evaluation import evaluate as evaluator
    joint,total,controls=evaluator(group,prime,packet["width"],rows,packet["probes"],classes,libraries,True)
    if sha256(joint.astype("<u2",copy=False).tobytes()).hexdigest()!=packet["evaluation_sha256"]:
        raise ArithmeticError("The integral symbolic variations give different singlet coordinates")
    cols=packet["evaluation_columns"]
    if len(set(cols))!=len(cols) or len(cols)!=len(rows) or any(not 0 <= c < joint.shape[1] for c in cols):
        raise ArithmeticError("Invalid singlet minor")
    det=determinant(joint[:,cols],prime)
    if not det or det!=packet["determinant"] or packet["rank_lower"]!=len(rows):
        raise ArithmeticError("The singlet minor is not certified")
    review_options = {"shared_trace_review":True} if shared_traces and not packet.get("shared_traces") else {}
    if rank_only:
        return dict(group=group,highest_weight=highest,spin=spin,prime=prime,determinant=det,
                    outgoing_lower=len(rows),nilpotence_checks=len(rows),
                    root_equations=(4 if highest==[5,5,5] else 2)*len(rows),
                    joint_coordinates=joint.size,literal_trace_values=total,numpy_controls=controls,**review_options)
    with ZipFile(data/f"{group}.zip") as archive:
        characters=json.loads(archive.read("characters.json"))
    column,=[c for c in characters["columns"] if c["weight"]==highest]
    cochains={b["spin"]:b["dimension"] for b in column["blocks"]}
    with ZipFile(data/"balanced.zip") as archive:
        top=json.loads(archive.read(group+"/top-review.json"))
    known={b["spin"]:0 for b in top["rows"] if b["complete"] and b["cohomology_upper"]==0}
    if known!={8:0,9:0}:
        raise ValueError("The two top spin rows are missing")
    flavours=json.loads((data/"spin-seven-flavours.json").read_bytes())
    representation,=[c for r in flavours if r["group"]==group for c in r["columns"] if c["weight"]==highest]
    known[7]=representation["highest"]
    if spin<6:
        if previous is None or (previous["group"],previous["highest_weight"],previous["spin"])!=(group,highest,spin+1):
            raise ValueError("This spin requires an independent rank receipt for its incoming differential")
        incoming=previous["outgoing_lower"]
    else:
        incoming=0
        for s in range(max(cochains),spin,-1):
            if cochains[s] and s not in known:
                raise ValueError("An upper cohomology rank is open")
            incoming=cochains[s]-incoming-known.get(s,0)
    dim=cochains[spin]
    upper=dim-incoming-len(rows)
    if upper<0:
        raise ArithmeticError("The known incoming and outgoing ranks exceed the character")
    record=dict(group=group,highest_weight=highest,spin=spin,dimension=dim,incoming=incoming,
                outgoing_lower=len(rows),cohomology_upper=upper,determinant=det,prime=prime,
                nilpotence_checks=len(rows),root_equations=(4 if highest==[5,5,5] else 2)*len(rows),joint_coordinates=joint.size,
                literal_trace_values=total,numpy_controls=controls,**review_options)
    if spin<6:
        record["incoming_lower"]=record.pop("incoming")
    return record


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("run","review"))
    for name in ("repository","libraries","out"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--group",choices=("G2","Sp3"))
    parser.add_argument("--spin",type=int,choices=range(1,10))
    parser.add_argument("--width",type=int)
    parser.add_argument("--weight",type=int,nargs=3)
    parser.add_argument("--source-factor",type=int)
    parser.add_argument("--shared-traces",action="store_true")
    parser.add_argument("--seed",type=int,default=12061206)
    parser.add_argument("--packet",type=Path)
    parser.add_argument("--incoming-review",type=Path)
    parser.add_argument("--rank-only",action="store_true",help="Verify the outgoing minor independently of adjacent ranks")
    a=parser.parse_args()
    if a.mode=="run":
        if a.group is None or a.spin is None or not a.width or a.width<1:
            parser.error("run requires the group, positive width and spin")
        if a.weight and (min(a.weight)<0 or sum(a.weight)!=15 or sorted(a.weight,reverse=True)!=a.weight):
            parser.error("Supply a dominant flavour weight of total degree fifteen")
        if a.source_factor is not None and a.source_factor<1:
            parser.error("The source sampling factor must be positive")
        result=run(a.repository.resolve(),a.libraries.resolve(),a.data,a.group,a.spin,a.width,a.seed,a.weight,a.source_factor,a.shared_traces)
    else:
        if a.packet is None:
            parser.error("review requires a packet")
        previous=json.loads(a.incoming_review.read_bytes()) if a.incoming_review else None
        result=review(a.repository.resolve(),a.libraries.resolve(),a.data,json.loads(a.packet.read_bytes()),previous,
                      rank_only=a.rank_only,shared_traces=a.shared_traces)
    a.out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print(result["group"],result["spin"],result.get("outgoing_lower",result.get("rank_lower")),result["determinant"])
