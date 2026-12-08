"""Certify proper products modulo the full incoming image on common noncommuting fields."""
import argparse
from copy import copy
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from compact_column import boundary_rank
from compressed_images import compiled, frame_slice, make_frame, setup
from modular_minors import determinant
from panel_minor import panel_minor
from review_compressed import literal_trace_evaluator
from review_three import dimensions


def recipes_at(group, weight, spin):
    from protected import monomials
    from sp_direct_hw_cartan_products_v1 import generators
    family=generators(251)
    recipes=[indices for indices in monomials(family,(spin,*weight),0) if len(indices)>=2]
    return family,recipes


def expand_recipe(family, recipe):
    from fortuity.bmn.words import Q_expr, mul_expr
    from protected import graph_expr
    value={():1}
    for index in recipe:
        factor={traces:c for (_,traces),c in family[index]["expr"].items()}
        value=mul_expr(value,factor)
    reduced={traces:c for (_,traces),c in graph_expr(value).items()}
    if graph_expr(Q_expr(reduced)):
        raise ArithmeticError("A proposed proper product fails universal closure")
    return reduced


def literal_rows(part, group, libraries, degree, expressions):
    from fortuity.bmn.words import content
    native=literal_trace_evaluator(part,group,libraries)
    result=np.zeros((len(expressions),part.ncols),dtype=np.int64)
    for first in range(0,len(expressions),24):
        subset=expressions[first:first+24]
        words=sorted({w for expr in subset for w in expr if sum(content(w)[3:6])==degree})
        if not words:
            continue
        location={w:i for i,w in enumerate(words)}
        values=native(words)
        for j,expr in enumerate(subset):
            for w,c in expr.items():
                if w in location:
                    result[first+j]+=int(c)*values[location[w]]
    return result%part.p


def product_rows(group, libraries, classes, packet, family, recipes, literal):
    from sp_graviton_singlets import product_values
    width,prime=packet["width"],packet["prime"]
    output=np.zeros((len(recipes),width),dtype=np.uint16)
    expressions=[expand_recipe(family,r) for r in recipes] if literal else None
    offset=0
    for spec in packet["probes"]:
        d,k,points,keep=spec["degree"],spec["k"],spec["points"],spec["keep"]
        frame=make_frame(classes,group,d,points,k,spec["seed"],prime)
        rng=np.random.Generator(np.random.PCG64(spec["seed"]+117))
        if packet.get("layout")=="cyclic":
            dest=(offset+rng.permutation(keep))%width
            offset+=keep
        else:
            dest=rng.permutation(width)[:keep]
        for first in range(0,points,64):
            end=min(first+64,points)
            part=copy(frame)
            part.P=end-first
            part.ncols=part.P*part.cpp
            part.L={l:(odd,v[first:end]) for l,(odd,v) in frame.L.items()}
            cols=dest[first*part.cpp:end*part.cpp]
            values=(literal_rows(part,group,libraries,d,expressions) if literal else
                    product_values(family,recipes,part,d))
            output[:,cols]=(output[:,cols]+values[:,:len(cols)])%prime
    return output


def materialize(classes,libraries,packet,path):
    from fortuity.bmn.words import content
    from numpy.lib.format import open_memmap
    group,prime,width=packet["group"],packet["prime"],packet["width"]
    words=[tuple(tuple(t) for t in traces) for traces in packet["witnesses"]]
    degrees=np.asarray([sum(content(w)[3:6]) for w in words])
    temporary=path.with_name(path.name+".partial")
    matrix=open_memmap(temporary,mode="w+",dtype="<u2",shape=(len(words),width))
    matrix.fill(0)
    offset=0
    for spec in packet["probes"]:
        d,keep=spec["degree"],spec["keep"]
        indices=np.flatnonzero(np.abs(degrees-d)==1)
        frame=make_frame(classes,group,d,spec["points"],spec["k"],spec["seed"],prime)
        rng=np.random.Generator(np.random.PCG64(spec["seed"]+117))
        if packet.get("layout")=="cyclic":
            dest=(offset+rng.permutation(keep))%width
            offset+=keep
        else:
            dest=rng.permutation(width)[:keep]
        for first in range(0,frame.P,48):
            stop=min(first+48,frame.P)
            cols=dest[first*frame.cpp:stop*frame.cpp]
            native=compiled(libraries,group,prime,frame_slice(frame,first,stop),d)
            for start in range(0,len(indices),480):
                rows=indices[start:start+480]
                incoming=native([words[i] for i in rows])
                pos=np.ix_(rows,cols)
                matrix[pos]=(matrix[pos]+incoming[:,:len(cols)])%prime
    if sha256(memoryview(matrix).cast("B")).hexdigest()!=packet["evaluation_sha256"]:
        raise ArithmeticError("Retained native rows fail the independent image checksum")
    matrix.flush()
    del matrix
    temporary.replace(path)


def arguments(repository,libraries,classes,folder,spin,matrix_path):
    packet=json.loads((folder/f"{spin+1}.json").read_bytes())
    review=json.loads((folder/f"{spin+1}-review.json").read_bytes())
    group,weight=packet["group"],tuple(packet["weight"])
    rank=boundary_rank(packet,review,group,weight,spin+1)
    dims=dimensions(repository,group,30,weight)
    next_rank=0
    if spin+2<len(dims):
        after=json.loads((folder/f"{spin+2}.json").read_bytes())
        checked=json.loads((folder/f"{spin+2}-review.json").read_bytes())
        next_rank=boundary_rank(after,checked,group,weight,spin+2)
    if rank!=dims[spin+1]-next_rank:
        raise ValueError("The adjacent minors do not prove the exact incoming rank")
    if not matrix_path.exists():
        materialize(classes,libraries,packet,matrix_path)
    matrix=np.load(matrix_path,mmap_mode="r",allow_pickle=False)
    if (matrix.dtype!=np.dtype("<u2") or matrix.shape!=(rank,packet["width"]) or
            sha256(memoryview(matrix).cast("B")).hexdigest()!=packet["evaluation_sha256"]):
        raise ArithmeticError("The incoming image differs from the independently certified rectangle")
    return group,weight,rank,matrix,packet


def run(repository,libraries,folder,spin,matrix_path,stored=None):
    classes=setup(repository)
    group,weight,rank,boundaries,packet=arguments(repository,libraries,classes,folder,spin,matrix_path)
    family,recipes=recipes_at(group,weight,spin)
    if stored is None:
        values=product_rows(group,libraries,classes,packet,family,recipes,False)
        joined=np.concatenate((boundaries,values))
        cols,rows,det=panel_minor(joined.T.copy(order="C"),packet["prime"])
        if rows[:rank]!=list(range(rank)):
            raise ArithmeticError("A certified incoming row is missing from the combined minor")
        chosen=[j-rank for j in rows[rank:]]
        return dict(group=group,weight=weight,spin=spin,prime=packet["prime"],incoming_rank=rank,
                    product_rank_lower=len(chosen),combined_rank=len(rows),candidates=len(recipes),
                    recipes=[recipes[i] for i in chosen],witnesses=[[family[j]["name"] for j in recipes[i]] for i in chosen],
                    columns=cols,determinant=det,evaluation_sha256=sha256(values[chosen].astype("<u2").tobytes()).hexdigest())
    chosen=[tuple(r) for r in stored["recipes"]]
    valid=set(recipes)
    if (stored["group"]!=group or tuple(stored["weight"])!=weight or stored["spin"]!=spin
            or stored["prime"]!=packet["prime"] or stored["incoming_rank"]!=rank or len(valid)!=stored["candidates"]
            or any(r not in valid for r in chosen) or len(set(chosen))!=len(chosen)):
        raise ValueError("Wrong product certificate")
    names=[[family[j]["name"] for j in r] for r in chosen]
    if json.loads(json.dumps(names))!=stored["witnesses"]:
        raise ArithmeticError("The named factors differ")
    values=product_rows(group,libraries,classes,packet,family,chosen,True)
    if sha256(values.astype("<u2",copy=False).tobytes()).hexdigest()!=stored["evaluation_sha256"]:
        raise ArithmeticError("Literal multitraces differ from the factorized product evaluations")
    cols=stored["columns"]
    size=rank+len(chosen)
    if (len(cols)!=size or len(set(cols))!=size or any(i<0 or i>=packet["width"] for i in cols)
            or stored["combined_rank"]!=size or stored["product_rank_lower"]!=len(chosen)):
        raise ValueError("The proposed combined minor is not square")
    square=np.concatenate((boundaries[:,cols],values[:,cols]))
    det=determinant(square,packet["prime"])
    if not det or det!=stored["determinant"]:
        raise ArithmeticError("The independently rebuilt combined determinant differs")
    return dict(group=group,weight=weight,spin=spin,incoming_rank=rank,product_rank_lower=len(chosen),
                combined_rank=size,prime=packet["prime"],determinant=det,literal_product_coordinates=values.size)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("repository","libraries","boundaries","matrix","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--spin",type=int,required=True)
    parser.add_argument("--review",type=Path)
    a=parser.parse_args()
    record=json.loads(a.review.read_bytes()) if a.review else None
    result=run(a.repository.resolve(),a.libraries.resolve(),a.boundaries,a.spin,a.matrix,record)
    a.out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print(result["group"],result["weight"],result["spin"],result["incoming_rank"],result["product_rank_lower"],result["determinant"])
