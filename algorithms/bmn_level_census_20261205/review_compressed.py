"""Recompute a joint image minor from symbolic variations and literal trace values."""
import argparse
from copy import copy
import ctypes
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from compressed_images import frame_library, make_frame, setup
from modular_minors import determinant
from review_three import dimensions, products
from three_flavour_products import proper_products


def literal_trace_evaluator(frame,group,libraries,*,narrow=None,packed=False):
    library, coefficient = frame_library(libraries, group, frame.p, narrow)
    symbol=library.trace_frame_evaluate_i32 if coefficient == np.int32 else library.trace_frame_evaluate
    def array(dtype):
        return np.ctypeslib.ndpointer(dtype=dtype,flags="C_CONTIGUOUS")
    symbol.argtypes=[ctypes.c_int]*5+[array(np.int32),array(np.uint64),array(coefficient),
                     ctypes.c_int,array(np.uint64),array(np.uint8),array(coefficient)]
    symbol.restype=ctypes.c_int
    raw=[np.ascontiguousarray(frame.L[i][1]).reshape(-1) for i in range(7)]
    offsets=np.asarray([0,0,*np.cumsum([a.size for a in raw[:-1]])],dtype=np.uint64)
    parities=np.asarray([0,*[frame.L[i][0] for i in range(7)]],dtype=np.int32)
    matrices=np.concatenate(raw)
    matrices=np.ascontiguousarray(matrices % frame.p if coefficient == np.int32 else matrices,dtype=coefficient)
    def evaluate(words):
        encoded = words if packed else [b"".join(bytes(l+1 for l in tr)+bytes(1) for tr in w) for w in words]
        starts=np.asarray([0,*np.cumsum([len(v) for v in encoded])],dtype=np.uint64)
        data=np.frombuffer(b"".join(encoded),dtype=np.uint8)
        values=np.empty((len(words),frame.ncols),dtype=coefficient)
        code=symbol(frame.k,frame.P,frame.degrees[0],frame.p,7,parities,offsets,matrices,
                    len(words),starts,data,values)
        if code:
            raise ArithmeticError("The literal trace backend rejected a target monomial")
        return values.astype(np.int64, copy=False)
    return evaluate


def review(repository,libraries,packet,python_traces=False,matrix_path=None):
    classes=setup(repository)
    from fortuity.bmn.words import Q_expr,Q_multi,charges_of_content,content

    prime,width=packet["prime"],packet["width"]
    group,spin,weight=packet["group"],packet["spin"],tuple(packet["weight"])
    if sum(weight)*2!=packet["level"] or prime not in (251,1009) or width<=0:
        raise ValueError("Wrong charge, modulus or probe width")
    source=[tuple(tuple(trace) for trace in multi) for multi in packet["witnesses"]]
    if len(set(source))!=len(source):
        raise ValueError("Repeated source")
    variations=[]
    for word in source:
        if charges_of_content(content(word))!=(spin,*weight):
            raise ArithmeticError("Source has the wrong native charge")
        v=Q_multi(word)
        if not v or Q_expr(v):
            raise ArithmeticError("Zero image or nonzero symbolic square")
        variations.append(v)
    degrees={w:sum(content(w)[3:6]) for v in variations for w in v}
    joint=np.zeros((len(source),width),dtype=np.uint16)
    full=controls=0
    prime_bytes=np.dtype("<u2")
    used=set()
    offset=0
    if packet.get("layout","permuted") not in ("permuted","cyclic"):
        raise ValueError("Unknown joint probe layout")
    for spec in packet["probes"]:
        d,k,points=spec["degree"],spec["k"],spec["points"]
        if d in used or not 0<=d<=k:
            raise ValueError("Wrong exterior degree inventory")
        used.add(d)
        frame=make_frame(classes,group,d,points,k,spec["seed"],prime)
        rng=np.random.Generator(np.random.PCG64(spec["seed"]+117))
        if packet.get("layout")=="cyclic":
            destination=(rng.permutation(spec["keep"])+offset)%width
            offset+=spec["keep"]
        else:
            destination=rng.permutation(width)[:spec["keep"]]
        if not 0 < len(destination)==spec["keep"] <= frame.ncols:
            raise ValueError("Invalid probe selection")
        term_batches=[]
        for j in range(0,len(source),400):
            subset=variations[j:j+400]
            words=sorted({w for v in subset for w in v if degrees[w]==d})
            if not words:
                continue
            index={w:i for i,w in enumerate(words)}
            rows,columns,coefficients=[],[],[]
            for i,v in enumerate(subset):
                for w,c in v.items():
                    if w in index:
                        rows.append(i)
                        columns.append(index[w])
                        coefficients.append(c)
            action=csr_matrix((coefficients,(rows,columns)),shape=(len(subset),len(words)),dtype=np.int64)
            term_batches.append((j,words,action))
        for first in range(0,points,48):
            stop=min(first+48,points)
            part=copy(frame)
            part.P=stop-first
            part.ncols=part.P*part.cpp
            part.L={l:(odd,v[first:stop]) for l,(odd,v) in frame.L.items()}
            native=literal_trace_evaluator(part,group,libraries)
            cols=destination[first*part.cpp:stop*part.cpp]
            for j,words,action in term_batches:
                if python_traces:
                    values=part.eval_words(words,dtype=np.int64)
                else:
                    values=native(words)
                    probes=sorted({0,len(words)//2,len(words)-1})
                    check=part.eval_words([words[i] for i in probes],dtype=np.int64)
                    if not np.array_equal(check,values[probes]):
                        raise ArithmeticError("NumPy exterior arithmetic disagrees with a literal trace")
                    controls+=check.size
                block=(action@values[:,:len(cols)])%prime
                rows=np.arange(j,j+action.shape[0])
                where=np.ix_(rows,cols)
                joint[where]=(joint[where]+block)%prime
                full+=values.size
        print(group,spin,d,full,flush=True)
    expected=packet["evaluation_sha256"]
    indices=packet["evaluation_columns"]
    if sha256(joint.astype(prime_bytes,copy=False).tobytes()).hexdigest()!=expected:
        raise ArithmeticError("The independent symbolic differential gives a different rectangle")
    if (len(indices)!=len(source) or len(set(indices))!=len(source)
            or any(not 0<=i<width for i in indices)):
        raise ValueError("Invalid joint minor coordinates")
    det=determinant(joint[:,indices],prime)
    if not det or det!=packet["determinant"] or len(source)!=packet["rank_lower"]:
        raise ArithmeticError("The independent joint determinant disagrees")
    if matrix_path is not None:
        with matrix_path.open("wb") as stream:
            np.save(stream,joint,allow_pickle=False)
    return dict(group=group,weight=weight,spin=spin,prime=prime,rank=len(source),determinant=det,
                joint_coordinates=joint.size,literal_trace_values=full,numpy_control_values=controls)


def upper_spin_seven(repository,libraries,packet,previous):
    if not (packet["weight"]==previous["weight"]==[5,5,5] and packet["level"]==previous["level"]==30
            and packet["group"]==previous["group"] and packet["spin"]==7):
        raise ValueError("Wrong upper-spin evidence")
    upper=next(r for r in previous["rows"] if r["spin"]==8)
    if not upper["complete"] or upper["cohomology_upper"]!=0:
        raise ValueError("Incomplete preceding spin-eight rank")
    group=packet["group"]
    dims=dimensions(repository,group,30,(5,5,5))
    w=proper_products(group,(5,5,5),7,12,2026120608)
    lower=products(group,(5,5,5),w)
    h=dims[7]-upper["outgoing"]-packet["rank_lower"]
    if h<lower:
        raise ArithmeticError("Incompatible native boundary and proper-product minors")
    return dict(group=group,dimension=dims[7],incoming=upper["outgoing"],outgoing=packet["rank_lower"],
                cohomology_upper=h,proper_lower=lower,complete=(h==lower),products=w)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("repository","libraries","packet","out"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--top-review",type=Path)
    p.add_argument("--python-traces",action="store_true")
    p.add_argument("--matrix",type=Path)
    a=p.parse_args()
    packet=json.loads(a.packet.read_bytes())
    repo,lib=a.repository.resolve(),a.libraries.resolve()
    result=review(repo,lib,packet,a.python_traces,a.matrix)
    if a.top_review:
        result["spin_seven"]=upper_spin_seven(repo,lib,packet,json.loads(a.top_review.read_bytes()))
    a.out.write_text(json.dumps(result,indent=2)+"\n")
    print(result["group"],result["rank"],result["determinant"],flush=True)
