"""Verify a pure trace by matching polarized colour indices on a complete rational target frame."""
import argparse
from collections import Counter
import ctypes
from itertools import product
import json
from math import factorial, lcm, prod
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from flint import fmpq, nmod_mat
import numpy as np

from low_levels import native
from cochains import as_word, pivots
from degree_ten_census import digest, read
from review import classical, multiplicity
from review_cartan_dressings import CoordinateCheck
from schur_characters import branching
from trace_coefficients import candidate


def backend(directory):
    source = Path(__file__).with_name("pure_trace_matchings.cpp")
    library = directory/"pure_trace_matchings.so"
    subprocess.run(["c++","-std=c++17","-O3","-shared","-fPIC",str(source),"-o",str(library)],check=True)
    lib = ctypes.CDLL(str(library))
    byte_array = np.ctypeslib.ndpointer(np.uint8,flags="C_CONTIGUOUS")
    lib.pure_frame.argtypes = [ctypes.c_int]*3+[byte_array,byte_array]
    lib.pure_frame.restype = ctypes.c_void_p
    lib.pure_rows.argtypes = [ctypes.c_void_p,ctypes.c_int,byte_array,
                              np.ctypeslib.ndpointer(np.int32,flags="C_CONTIGUOUS")]
    lib.pure_release.argtypes = [ctypes.c_void_p]
    lib.pure_release.restype = None
    return lib


def verify_content(lib, n, content, expression, rng):
    from fortuity.full.wordenum import multitraces_with_content
    y = len(content)
    letters = sorted(set(content))
    indices = {l:i for i,l in enumerate(letters)}
    shape = tuple((True,content.count(l)) for l in letters)
    if (any(l[2] for l in content) or y > 10 or
            2**y*prod(factorial(m) for _,m in shape) >= 2**31):
        raise ValueError("The polarized coefficient exceeds its integer domain")
    words = sorted(multitraces_with_content(content,y))
    if not set(expression).issubset(words):
        raise ValueError("The literal derivative leaves the native word frame")
    ordered = [tuple(tuple(indices[l] for l in tr) for tr in w) for w in words]
    labels = np.asarray([indices[l] for l in content],dtype=np.uint8)
    traces = np.asarray([[2*l+int(k+1==len(tr)) for tr in w for k,l in enumerate(tr)]
                         for w in ordered],dtype=np.uint8)
    handle = lib.pure_frame(n,y,len(words),labels,traces)
    if not handle:
        raise ArithmeticError("Polarization of the native word frame failed")
    scale = lcm(*(int(c.q) for c in expression.values()))
    values = [int(expression.get(w,0)*scale) for w in words]
    expected = multiplicity(n,tuple(sorted((m,odd) for odd,m in shape)))
    prime = 1000033
    seen, selected, probes = set(), [], []
    try:
        for _ in range(96):
            batch = []
            count = min(160,max(32,expected-len(selected)+12))
            for attempt in range(300*count):
                m = candidate(rng.choice(ordered),n,shape,rng)
                if m is not None and m not in seen:
                    batch.append(m)
                    seen.add(m)
                    if len(batch)==count:
                        break
            if not batch:
                break
            coords = np.asarray(batch,dtype=np.uint8)
            rows = np.empty((len(batch),len(words)),dtype=np.int32)
            if lib.pure_rows(handle,len(batch),coords,rows):
                raise ArithmeticError("Invalid traceless matrix-unit coordinates")
            for row in rows:
                if sum(int(row[j])*values[j] for j in np.flatnonzero(row)):
                    raise ArithmeticError("The literal derivative is nonzero on four colours")
            pool, names = selected+rows.tolist(), probes+batch
            keep = pivots(nmod_mat(pool,prime).transpose())
            selected, probes = [pool[k] for k in keep], [names[k] for k in keep]
            if len(keep)>expected:
                raise ArithmeticError("The polarized frame exceeds the finite colour character")
            if len(keep)==expected:
                break
        if len(selected)!=expected:
            raise ArithmeticError(("Incomplete polarization frame",shape,len(selected),expected))
        matrix = nmod_mat(selected,prime)
        columns = pivots(matrix)
        determinant = int(nmod_mat([[row[j] for j in columns] for row in selected],prime).det())
        if not determinant:
            raise ArithmeticError("Singular polarized target frame")
        return dict(content=content,stable=len(words),finite=expected,derivative_terms=len(expression),
                    determinant=determinant)
    finally:
        lib.pure_release(handle)


def parent_counts(data,n,a,b):
    paths = [data/f"su{n}-schur8.json",data/f"su{n}-schur-survivors.json",
             data/f"su{n}-degree10-census.json"]
    eight,nine,ten = map(read,paths)
    complete = {9:next(r for r in nine["degrees"] if r["degree"]==9),10:ten["degree_ten"]}
    for layer in complete.values():
        if layer["diagram_count"]!=len(layer["detected"]):
            raise ValueError("Incomplete lower cohomology table")
    counts = {}
    for i,j in product(range(a+1),range(b+1)):
        q = i+j
        if q==0 or q>=a+b-1:
            continue
        weights = branching((i,j,0,0,0))
        if q<=eight["maximum"]:
            layer = eight["degrees"][q]
            negative = sum(weights.get(tuple(shape),0)*row[5*k+2]
                           for shape,row in zip(layer["diagrams"],layer["multiplicities"],strict=True)
                           for k,(_,p) in enumerate(layer["coordinates"]) if p==-1)
        else:
            negative = sum(weights.get(tuple(item["diagram"]),0)*item["negative_parity"]
                           for item in complete[q]["detected"])
        if negative:
            raise ArithmeticError(("A negative-parity proper factor requires comparison",i,j,negative))
        counts[i,j] = negative
    return [[i,j,v] for (i,j),v in counts.items()],{p.name:digest(p) for p in paths}


def review(repository,data,scan,cycle):
    su = native(repository)
    r = read(cycle)
    s = read(scan)
    a,b = s["selected"]
    n = s["colours"]
    w, y = (a,b,0,0,0),r["length"]
    if (r["scan_sha256"]!=digest(scan) or r["weight"]!=list(w) or r["colours"]!=n
            or r["sector_parity"]!=-1 or y%2!=1):
        raise ValueError("The trace differs from the registered input")
    trace = {as_word(word):fmpq(c) for word,c in r["trace"]}
    if len(trace)!=len(r["trace"]) or not all(trace.values()):
        raise ValueError("Invalid rational trace term")
    literal,reverse,raised = Counter(),Counter(),Counter()
    for word,c in trace.items():
        content = [l for tr in word for l in tr]
        if (len(content)!=y or any(l[2] for l in content)
                or (sum(l[0] for l in content),sum(l[1] for l in content))!=(a,b)):
            raise ValueError("A term is outside the selected charge")
        sign,partner = su.conjugate_word(word)
        reverse[partner] += sign*c
        for v,k in classical(word).items():
            literal[v] += c*k
        for i,tr in enumerate(word):
            for j,(u,v,_) in enumerate(tr):
                if v:
                    change = tr[:j]+((u+1,v-1,()),)+tr[j+1:]
                    phase,dest = su.canonical_multi(word[:i]+(change,)+word[i+1:])
                    if phase:
                        raised[dest] += phase*(u+1)*c
    if reverse!={v:-c for v,c in trace.items()} or any(raised.values()):
        raise ArithmeticError("Conjugation or the rotation highest-weight equation failed")
    by_content = {}
    for word,c in literal.items():
        if c:
            key = tuple(sorted(l for tr in word for l in tr))
            by_content.setdefault(key,{})[word] = c
    if sum(map(len,by_content.values()))!=r["unreduced_terms"]:
        raise ArithmeticError("The literal differentiation count disagrees")
    letters = [(i,j,()) for i in range(a+1) for j in range(b+1) if i or j]
    diagonal = CoordinateCheck(None,n,w,letters)
    evaluated = diagonal.polynomial(trace.items())
    declared = {diagonal.monomial(key,(1+sum(w)).bit_length(),y):fmpq(value) for key,value in r["cartan"]}
    if not evaluated or evaluated!=declared:
        raise ArithmeticError("Independent diagonal coefficients disagree")
    rng = Random(912493)
    checks = []
    with TemporaryDirectory() as folder:
        lib = backend(Path(folder))
        for key,expression in sorted(by_content.items()):
            checks.append(verify_content(lib,n,key,expression,rng))
            print("Polarized target",len(checks),checks[-1]["finite"],flush=True)
    # At most 2(n-1) distinct odd diagonal generators have Taylor degree one.
    minimum_degree = y+max(0,y-2*(n-1))
    if minimum_degree<=a+b-1:
        raise ArithmeticError("Translation parents require an explicit diagonal comparison")
    parents,pins = parent_counts(data,n,a,b)
    return dict(cycle_sha256=digest(cycle),weight=w,length=y,trace_terms=len(trace),
                unreduced_terms=r["unreduced_terms"],diagonal_coefficients=len(evaluated),
                highest_weight=True,prime=1000033,target_frames=checks,proper_negative=parents,
                lower_sha256=pins,degree_one_traces=0,minimum_cartan_degree=minimum_degree,
                translation_parent_degrees=[a+b-1,a+b-1])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--scan",type=Path,required=True)
    p.add_argument("--cycle",type=Path,required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args=p.parse_args()
    result=review(args.repository.resolve(),args.data,args.scan,args.cycle)
    raw=(json.dumps(result,separators=(",",":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes()!=raw:
        raise ArithmeticError("The independent rational review differs")
