"""Native coefficient functionals and complete, injective finite frames."""
from collections import defaultdict
import ctypes
from functools import cache
from math import factorial,prod
import os
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

from flint import nmod_mat
import numpy as np
from scipy.sparse import csr_matrix

def pivots(matrix):
    reduced,rank=matrix.rref()
    return [next(j for j in range(matrix.ncols()) if reduced[i,j]) for i in range(rank)]


def candidate(word,colours,shape,random):
    coordinates=[[] for _ in shape]
    for trace in word:
        route=[random.randrange(colours) for _ in trace]
        for label,first,second in zip(trace,route,route[1:]+route[:1],strict=True):
            if first==second==colours-1:first=second=random.randrange(colours-1)
            site=first*colours+second
            if site in coordinates[label]:return None
            coordinates[label].append(site)
    return tuple(site for group in coordinates for site in sorted(group))


@cache
def backend():
    pinned=os.environ.get("QUANTUM_NATIVE_COEFFICIENT_LIBRARY")
    if pinned:
        retained=Path(pinned).resolve()
        library=retained
    else:
        if os.environ.get("QUANTUM_TRIAL_ENVELOPE"):
            raise ValueError("A frozen generic coefficient library must be prepared before task disclosure")
        retained=TemporaryDirectory(prefix="native-coefficient-build-")
        library=Path(retained.name)/"trace_coefficients.so"
        source=Path(__file__).resolve().with_name("trace_coefficients_native.cpp")
        subprocess.run(["c++","-O3","-std=c++17","-shared","-fPIC",str(source),"-o",str(library)],check=True)
    routine=ctypes.CDLL(str(library)).trace_coefficients
    byte_array=np.ctypeslib.ndpointer(np.uint8,flags="C_CONTIGUOUS")
    coordinate_array=np.ctypeslib.ndpointer(np.uint32,flags="C_CONTIGUOUS")
    integer_array=np.ctypeslib.ndpointer(np.int64,flags="C_CONTIGUOUS")
    routine.argtypes=[ctypes.c_int]*4+[byte_array,ctypes.c_uint,byte_array,coordinate_array,integer_array]
    routine.restype=ctypes.c_int
    return retained,routine


def groups(expressions):
    entries=defaultdict(dict)
    for j,expression in enumerate(expressions):
        for word,value in expression.items():
            content=tuple(sorted(letter for trace in word for letter in trace))
            entries[content].setdefault(word,{})[j]=value
    result=[]
    for content,words in sorted(entries.items()):
        items=sorted(words)
        letters=sorted(set(content));labels={letter:i for i,letter in enumerate(letters)}
        named=[tuple(tuple(labels[letter] for letter in trace) for trace in word) for word in items]
        types=tuple((True,content.count(letter)) for letter in letters)
        traces=np.asarray([[2*label+int(j+1==len(trace)) for trace in word for j,label in enumerate(trace)]
                           for word in named],np.uint8)
        slots=np.asarray([labels[letter] for letter in content],np.uint8)
        rows,columns,values=[],[],[]
        for i,word in enumerate(items):
            for j,value in words[word].items():
                if not -(2**63)<int(value)<2**63:
                    raise OverflowError("A complete native integral coefficient exceeds int64")
                rows.append(i);columns.append(j);values.append(int(value))
        matrix=csr_matrix((np.asarray(values,np.int64),(rows,columns)),shape=(len(items),len(expressions)))
        result.append((content,named,types,slots,traces,matrix))
    return result


def finite_map(colours,framed,dimension,prime):
    """Find a nonzero full-character minor of actual coefficient functionals."""
    random=Random(43391+colours*prime+len(framed))
    selected,coordinates=[],[]
    seen=[set() for _ in framed]
    for content,named,types,slots,traces,matrix in framed:
        length=len(content)
        bound=prod(factorial(count) for _,count in types)*2**length
        bounds=[0]*matrix.shape[1]
        for column,value in zip(matrix.indices,matrix.data,strict=True):
            bounds[int(column)]+=abs(int(value))
        column_bound=max(bounds,default=0)
        if not 2<=length<=30 or bound>=2**63 or column_bound*bound>=2**63:
            raise OverflowError("A complete native coefficient matrix exceeds the checked int64 product bound")
    _,evaluate=backend()
    no_gain=0
    for turn in range(50):
        new,names=[],[]
        for index,(content,named,types,slots,traces,matrix) in enumerate(framed):
            length=len(content);batch=[]
            for attempt in range(640):
                monomial=candidate(random.choice(named),colours,types,random)
                if monomial is not None and monomial not in seen[index]:
                    batch.append(monomial);seen[index].add(monomial)
                    if len(batch)==24:break
            if not batch:continue
            sites=np.asarray(batch,np.uint32)
            rows=np.empty((len(batch),len(named)),np.int64)
            if evaluate(colours,length,len(named),len(batch),slots,(1<<length)-1,traces,sites,rows):
                raise ArithmeticError("A complete native coefficient evaluation failed")
            values=(csr_matrix(rows,dtype=np.int64)@matrix).toarray()%prime
            for monomial,row in zip(batch,values,strict=True):
                if row.any():new.append(row.tolist());names.append([index,monomial])
        pool,points=selected+new,coordinates+names
        if not pool:continue
        chosen=pivots(nmod_mat(pool,prime).transpose())
        no_gain=no_gain+1 if len(chosen)==len(selected) else 0
        selected=[pool[j] for j in chosen];coordinates=[points[j] for j in chosen]
        if len(selected)>dimension:
            raise ArithmeticError("Native coefficients exceed the complete finite character")
        if len(selected)==dimension or no_gain==4:break
    if len(selected)!=dimension:
        raise RuntimeError(f"The complete finite character was not saturated: {len(selected)} of {dimension}")
    columns=pivots(nmod_mat(selected,prime))
    determinant=int(nmod_mat([[row[j] for j in columns] for row in selected],prime).det()) if dimension else 1
    if not determinant:raise ArithmeticError("A complete native coefficient frame is singular")
    return dict(rank=len(columns),determinant=determinant,columns=columns,rows=coordinates)
