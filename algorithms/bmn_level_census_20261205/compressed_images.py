"""Certify a charge-block image with joint linear probes on all its target fermion degrees."""
import argparse
import ctypes
from hashlib import sha256
from math import ceil, comb
from pathlib import Path
from types import SimpleNamespace
import json
import sys

import numpy as np

from panel_minor import panel_minor
from three_flavour_products import ordinary_dimensions


def setup(repository):
    drivers=repository/"algorithms/bmn_rank_certificates_20261117/runtime/work/sp3-native.nosync"
    sys.path.insert(0,str(drivers))
    import g2_bmn_native_v1
    from fortuity.hwcoh.evalg import Frame
    return Frame,g2_bmn_native_v1.Frame


def make_frame(classes,group,degree,points,k,seed,prime):
    if group=="G2":
        return classes[1](degree,points,seed,prime,k=k)
    if group=="Sp3":
        return classes[0](3,points,k,[degree],seed=seed,p=prime,group="Sp")
    raise ValueError(group)


def frame_library(libraries, group, prime, narrow=None):
    size={"G2":7,"Sp3":6}[group]
    name = f"bmn_derivation_rank_v1_d{size}_p{prime}"
    if narrow is None:
        narrow = prime == 251 and (libraries/(name+"_i32.dylib")).is_file()
    if narrow and prime != 251:
        raise ValueError("The 32-bit evaluation requires prime 251")
    coefficient = np.int32 if narrow else np.int64
    library=ctypes.CDLL(str(libraries/(name+("_i32.dylib" if narrow else ".dylib"))))
    return library, coefficient


def compiled(libraries,group,prime,frame,degree,*,narrow=None):
    from fortuity.bmn.words import QLET
    library, coefficient = frame_library(libraries, group, prime, narrow)
    def vector(dtype):
        return np.ctypeslib.ndpointer(dtype=dtype,flags="C_CONTIGUOUS")
    i,u,q,b=vector(np.int32),vector(np.uint64),vector(coefficient),vector(np.uint8)
    native=library.bmn_derivation_evaluate_i32 if coefficient == np.int32 else library.bmn_derivation_evaluate
    native.argtypes=[ctypes.c_int]*5+[i,u,q,ctypes.c_int,i,ctypes.c_int,u,b,q]
    native.restype=ctypes.c_int
    parity=np.zeros(8,dtype=np.int32)
    offsets=np.zeros(8,dtype=np.uint64)
    values=[]
    offset=0
    for l,(odd,raw) in sorted(frame.L.items()):
        a=np.ascontiguousarray(raw % prime if coefficient == np.int32 else raw,dtype=coefficient).ravel()
        parity[l+1]=odd
        offsets[l+1]=offset
        offset+=len(a)
        values.append(a)
    matrices=np.concatenate(values)
    rules=np.asarray([(l+1,s,a+1,b+1) for l,r in sorted(QLET.items()) for s,(a,b) in r],dtype=np.int32)
    def evaluate(words):
        buf=bytearray()
        ends=[0]
        for word in words:
            for trace in word:
                buf.extend(l+1 for l in trace)
                buf.append(0)
            ends.append(len(buf))
        data=np.frombuffer(buf,dtype=np.uint8)
        out=np.empty((len(words),frame.ncols),dtype=coefficient)
        status=native(frame.k,frame.P,degree,prime,7,parity,offsets,matrices,len(rules),rules,len(words),
                      np.asarray(ends,dtype=np.uint64),data,out)
        if status:
            raise ArithmeticError("The pinned graded matrix evaluator rejected the native words")
        return out.astype(np.int64, copy=False)
    return evaluate


def frame_slice(frame,start,end):
    n=end-start
    return SimpleNamespace(L={l:(p,v[start:end]) for l,(p,v) in frame.L.items()},k=frame.k,P=n,
                           ncols=n*frame.cpp)


def probes(dimensions,source,width,seed):
    result=[]
    for degree,count in sorted(dimensions.items()):
        incident=source.get(degree-1,0)+source.get(degree+1,0)
        if not incident:
            continue
        n=min(count+12,incident+12,width)
        k=degree+2 if degree else 0
        points=ceil(n/comb(k,degree))
        result.append(dict(degree=degree,keep=n,k=k,points=points,seed=seed+degree*101))
    return result


def column_map(probe,width):
    rng=np.random.Generator(np.random.PCG64(probe["seed"]+117))
    return rng.permutation(width)[:probe["keep"]]


def source_words(spin,weight):
    from fortuity.bmn.words import contents_of_sector
    from invariants import trace_monomials
    rows=[]
    for content in contents_of_sector((spin,*weight)):
        rows.extend((sum(content[3:6]),word) for paths,word in trace_monomials(content) if not paths)
    return rows


def choose_sources(words, dimensions, factor, seed):
    if factor is None:
        return words
    if factor < 1:
        raise ValueError("The source sampling factor must be positive")
    groups = {}
    for i,(degree,_) in enumerate(words):
        groups.setdefault(degree,[]).append(i)
    rng = np.random.Generator(np.random.PCG64(seed))
    chosen = []
    for degree,indices in sorted(groups.items()):
        count = min(len(indices),factor*dimensions.get(degree,0)+32)
        chosen.extend(rng.choice(indices,size=count,replace=False).tolist())
    return [words[i] for i in sorted(chosen)]


def run(repository,libraries,chars,weight,spin,width,prime,seed,out,source_factor=None,cyclic=False):
    if width < 1 or prime not in (251,1009) or tuple(sorted(weight,reverse=True)) != tuple(weight):
        raise ValueError("Supply a positive probe width, a supported prime and a dominant weight")
    classes=setup(repository)
    group=chars["group"]
    dims=ordinary_dimensions(chars,weight)
    if not 0 < spin < len(dims):
        raise ValueError("The source spin must be positive and present in the charge block")
    table=probes(dims[spin-1],dims[spin],width,seed)
    words=source_words(spin,weight)
    original_count=len(words)
    words=choose_sources(words,dims[spin],source_factor,seed+spin)
    values=np.zeros((len(words),width),dtype=np.uint16)
    offset=0
    for probe in table:
        d=probe["degree"]
        frame=make_frame(classes,group,d,probe["points"],probe["k"],probe["seed"],prime)
        indices=np.array([i for i,(deg,_) in enumerate(words) if abs(deg-d)==1],dtype=int)
        if cyclic:
            rng=np.random.Generator(np.random.PCG64(probe["seed"]+117))
            target=(offset+rng.permutation(probe["keep"]))%width
            offset+=probe["keep"]
        else:
            target=column_map(probe,width)
        for first in range(0,frame.P,48):
            stop=min(frame.P,first+48)
            cols=target[first*frame.cpp:stop*frame.cpp]
            evaluate=compiled(libraries,group,prime,frame_slice(frame,first,stop),d)
            for start in range(0,len(indices),480):
                rows=indices[start:start+480]
                coords=np.ix_(rows,cols)
                mat=evaluate([words[int(i)][1] for i in rows])
                values[coords]=(values[coords]+mat[:,:len(cols)])%prime
        print(group,spin,d,probe["keep"],len(indices),flush=True)
    selected,cols,det=panel_minor(values,prime)
    witnesses=[words[i][1] for i in selected]
    result=dict(group=group,level=chars["level"],weight=weight,spin=spin,prime=prime,seed=seed,
                probes=table,width=width,witnesses=witnesses,evaluation_columns=cols,determinant=det,
                evaluation_sha256=sha256(values[selected].astype("<u2").tobytes()).hexdigest(),
                original_sources=original_count,rank_lower=len(selected))
    if source_factor is not None:
        result.update(source_factor=source_factor,sampled_sources=len(words))
    if cyclic:
        result["layout"]="cyclic"
    out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print("rank",len(selected),"determinant",det,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("repository","libraries","characters","out"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--weight",nargs=3,type=int,required=True)
    p.add_argument("--spin",type=int,required=True)
    p.add_argument("--width",type=int,required=True)
    p.add_argument("--prime",type=int,choices=(251,1009),default=251)
    p.add_argument("--seed",type=int,default=120607)
    p.add_argument("--source-factor",type=int)
    p.add_argument("--cyclic",action="store_true")
    a=p.parse_args()
    run(a.repository.resolve(),a.libraries.resolve(),json.loads(a.characters.read_bytes()),tuple(a.weight),
        a.spin,a.width,a.prime,a.seed,a.out,a.source_factor,a.cyclic)
