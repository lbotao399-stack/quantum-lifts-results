"""Certify products by evaluating positive-degree trace factors on diagonal exterior algebras."""
import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import ctypes
from functools import cache
from hashlib import shake_256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from bmn_sources import SOURCE_BLOBS, highest_columns
from cartan_dressings import Diagonal, PRIME, odd_prefix
from degree_ten_census import digest, read

from exact_window_charges import known_lengths
from low_levels import native
from mixed_product_faces import factors
from schur_characters import branching


def point(sample, count, lanes):
    stream = shake_256(f"unitary-products/{lanes}/{sample}".encode()).digest(8*count)
    return [(int.from_bytes(stream[8*i:8*i+4],"big")+1,
             int.from_bytes(stream[8*i+4:8*i+8],"big")%lanes) for i in range(count)]


def exterior_product(left, right):
    out=Counter()
    for i,c in left.items():
        sign=odd_prefix(i)
        for j,d in right.items():
            if not i&j:
                out[i|j]+=(-1 if (sign&j).bit_count()%2 else 1)*c*d
    return {k:v%PRIME for k,v in out.items() if v%PRIME}


def evaluate_factors(chart, generators, points):
    field_mask=(1<<chart.width)-1

    @cache
    def evaluate(even, odd):
        value, mask=1,0
        while even:
            index=((even&-even).bit_length()-1)//chart.width
            exponent=(even>>(index*chart.width))&field_mask
            even-=exponent<<(index*chart.width)
            value=value*pow(points[index][0],exponent,PRIME)%PRIME
        while odd:
            bit=odd&-odd
            index=bit.bit_length()-1
            coefficient,lane=points[index]
            if (1<<lane)&mask:
                return 0,0
            if (mask>>(lane+1)).bit_count()%2:
                value=-value
            mask|=1<<lane
            value=value*coefficient%PRIME
            odd-=bit
        return mask,value

    values=[]
    for _,_,_,poly in generators:
        out=Counter()
        for monomial,coefficient in poly.items():
            mask,value=evaluate(*monomial)
            out[mask]+=coefficient*value
        values.append({k:v%PRIME for k,v in out.items() if v%PRIME})
    evaluate.cache_clear()
    return values


def product_recipes(weight, generators):
    recipes=defaultdict(list)
    def visit(left,start,recipe,length):
        if not any(left):
            if len(recipe)>=2:
                recipes[length].append(recipe)
            return
        for i in range(start,len(generators)):
            w,y,_,_=generators[i]
            if all(v<=k for v,k in zip(w,left,strict=True)):
                odd=(y+sum(w[2:]))%2
                visit(tuple(k-v for k,v in zip(left,w,strict=True)),i+odd,(*recipe,i),length+y)
    visit(weight,0,(),0)
    return recipes


@cache
def row_backend():
    directory=TemporaryDirectory()
    path=Path(directory.name)/"product_rows.so"
    subprocess.run(["c++","-std=c++17","-O3","-shared","-fPIC",str(Path(__file__).with_name("product_row_minor.cpp")),
                    "-o",str(path)],check=True)
    lib=ctypes.CDLL(str(path))
    lib.product_rows_create.argtypes=[ctypes.c_int]
    lib.product_rows_create.restype=ctypes.c_void_p
    lib.product_rows_free.argtypes=[ctypes.c_void_p]
    lib.product_rows_free.restype=None
    lib.product_rows_insert.argtypes=[ctypes.c_void_p,np.ctypeslib.ndpointer(dtype=np.intc,flags="C_CONTIGUOUS"),
                                      ctypes.POINTER(ctypes.c_int)]
    lib.product_rows_insert.restype=ctypes.c_int
    return directory,lib


def known_kernel_products(data, source, n, w):
    """Transport the proper graviton in the singlet killed by diagonal restriction."""
    shape = (3,3,3,3)
    multiplicity = branching(w).get(shape,0) if n == 3 and sum(w) == 12 else 0
    if not multiplicity:
        return {}
    restriction = data/"su3-degree12-restriction.json"
    packet = read(restriction)
    singlet = highest_columns(source,n)[4,4,4][3]
    if (packet["upstream_git_blob"] != SOURCE_BLOBS[n]
            or packet["kernel"] != [{"length":9,"diagram":list(shape),"copies":1}]
            or singlet[4:] != (1,1)):
        raise ArithmeticError("The derivative-free graviton in the diagonal kernel is missing")
    return dict(length=9, diagram=shape, multiplicity=multiplicity, input_sha256=digest(restriction))


def weight_certificate(su,n,w,dimensions,lanes,kernel=None):
    chart=Diagonal(n,w)
    generators=factors(su,n,w,chart)
    chart.word.cache_clear()
    chart.trace.cache_clear()
    recipes=product_recipes(w,generators)
    indices=defaultdict(list)
    columns=defaultdict(list)
    targets = list(dimensions)
    if kernel:
        targets[kernel["length"]] -= kernel["multiplicity"]
        if min(targets)<0:
            raise ArithmeticError("The transported kernel exceeds the cohomology")
    pending={y for y,h in enumerate(targets) if h}
    if any(len(recipes[y])<targets[y] for y in pending):
        raise ArithmeticError(("Insufficient candidate products",w,dimensions,{y:len(r) for y,r in recipes.items()}))
    completed={}
    used=set()
    samples=0
    _,lib=row_backend()
    with ExitStack() as storage:
        spaces={}
        for y in pending:
            spaces[y]=lib.product_rows_create(len(recipes[y]))
            if not spaces[y]:
                raise MemoryError("Cannot allocate the product minor")
            storage.callback(lib.product_rows_free,spaces[y])
        while pending and samples<4*max(dimensions)+10:
            sample=samples
            samples+=1
            values=evaluate_factors(chart,generators,point(sample,len(chart.basis)*(n-1),lanes))
            @cache
            def prefix_value(recipe):
                if len(recipe)==1:
                    return values[recipe[0]]
                return exterior_product(prefix_value(recipe[:-1]),values[recipe[-1]])
            for y in sorted(pending):
                masks=set()
                new=np.zeros((1<<lanes,len(recipes[y])),dtype=np.intc)
                for j,recipe in enumerate(recipes[y]):
                    poly=exterior_product(prefix_value(recipe[:-1]),values[recipe[-1]])
                    for mask,v in poly.items():
                        new[mask,j]=v
                        masks.add(mask)
                determinant=ctypes.c_int()
                for mask in sorted(masks):
                    pivot=lib.product_rows_insert(spaces[y],new[mask],ctypes.byref(determinant))
                    if pivot==-2:
                        raise MemoryError("Cannot extend the product minor")
                    if pivot>=0:
                        indices[y].append((sample,mask))
                        columns[y].append(pivot)
                if len(columns[y])>targets[y]:
                    raise ArithmeticError(("A closed product rank exceeds the cohomology",w,y))
                if len(columns[y])==targets[y]:
                    selected=[recipes[y][j] for j in sorted(columns[y])]
                    completed[y]=dict(length=y,rows=indices[y],products=selected,determinant=determinant.value)
                    used.update(i for rec in selected for i in rec)
                    pending.remove(y)
                    print("Length",y,"diagonal rank",targets[y],"samples",samples,flush=True)
            prefix_value.cache_clear()
    if pending:
        raise ArithmeticError(("Unsaturated lengths",w,{y:(len(indices[y]),targets[y]) for y in pending}))
    lengths=[completed[y] for y in sorted(completed)]
    lookup={old:new for new,old in enumerate(sorted(used))}
    factors_used=[]
    for i in sorted(used):
        wt,y,trace,_=generators[i]
        if not any(wt) or any(su.differential(trace).values()):
            raise ArithmeticError("A selected factor has nonzero native differential")
        factors_used.append(dict(weight=wt,length=y,terms=[[word,c] for word,c in sorted(trace.items())]))
    for row in lengths:
        row["products"]=[[lookup[i] for i in rec] for rec in row["products"]]
    face = dict(weight=w,lanes=lanes,samples=samples,cohomology_by_length=dimensions,
                factors=factors_used,lengths=lengths)
    if kernel:
        face["proper_products_in_cartan_kernel"] = kernel
    return face


def calculate(repository,data,source,census,n,weights,lanes,extension=None):
    if lanes<1 or len(set(weights))!=len(weights):
        raise ValueError("Duplicate weights or no exterior generators")
    known,pins=known_lengths(data,n,source,census,extension)
    su=native(repository)
    faces=[]
    for w in weights:
        if len(w)!=5 or min(w)<0 or not sum(w):
            raise ValueError("Expected a positive native five-component weight")
        char=branching(w)
        h=[sum(m*known[s][y] for s,m in char.items()) for y in range(sum(w)+1)]
        faces.append(weight_certificate(su,n,w,h,lanes,known_kernel_products(data,source,n,w)))
        print(w,h,flush=True)
    return dict(colours=n,prime=PRIME,derivative_free_blob=SOURCE_BLOBS[n],
                input_sha256=pins,faces=faces)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("repository","source","census"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--extension",type=Path)
    p.add_argument("--colours",type=int,choices=(3,4),required=True)
    p.add_argument("--weight",type=int,nargs=5,action="append",required=True)
    p.add_argument("--lanes",type=int,required=True)
    m=p.add_mutually_exclusive_group(required=True)
    m.add_argument("--out",type=Path)
    m.add_argument("--verify",type=Path)
    a=p.parse_args()
    record=calculate(a.repository.resolve(),a.data,a.source,a.census,a.colours,list(map(tuple,a.weight)),a.lanes,a.extension)
    raw=(json.dumps(record,separators=(",",":"))+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes()!=raw:
        raise ArithmeticError("The diagonal evaluation certificate differs")
