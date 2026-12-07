"""Separate finite traces by integral polynomial coefficients up to the Weyl dimension."""
import ctypes
from functools import cache
from math import factorial, prod
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from flint import fmpq_mat, nmod_mat

from cochains import pivots


@cache
def backend():
    directory = TemporaryDirectory()
    library = Path(directory.name) / "trace_coefficients.so"
    source = Path(__file__).with_suffix(".cpp")
    subprocess.run(["c++","-O3","-std=c++17","-shared","-fPIC",str(source),"-o",str(library)], check=True)
    routine = ctypes.CDLL(str(library)).trace_coefficients
    byte_array = np.ctypeslib.ndpointer(dtype=np.uint8,flags="C_CONTIGUOUS")
    integer_array = np.ctypeslib.ndpointer(dtype=np.int64,flags="C_CONTIGUOUS")
    routine.argtypes = [ctypes.c_int]*4 + [byte_array,ctypes.c_uint,byte_array,byte_array,integer_array]
    routine.restype = ctypes.c_int
    return directory,routine


def candidate(word, n, shape, rng):
    coordinates = [[] for _ in shape]
    for trace in word:
        route = [rng.randrange(n) for _ in trace]
        for label,i,j in zip(trace,route,route[1:]+route[:1],strict=True):
            if i == j == n-1:
                i = j = rng.randrange(n-1)
            site = i*n+j
            if shape[label][0] and site in coordinates[label]:
                return None
            coordinates[label].append(site)
    return tuple(site for group in coordinates for site in sorted(group))


def quotient(n, shape, words, dimension):
    count = len(words)
    if n not in (3,4,5) or not 0 <= dimension <= count:
        raise ValueError("Unexpected colour rank or character dimension")
    if not dimension:
        return (), [[] for _ in words]
    if count == dimension:
        return tuple(range(count)), [[str(int(i==j)) for j in range(count)] for i in range(count)]
    labels = np.asarray([i for i,(_,m) in enumerate(shape) for _ in range(m)],dtype=np.uint8)
    length = len(labels)
    bound = prod(factorial(m) for _,m in shape) * n**max(map(len,words))
    if dimension > count or not 1 <= length <= 15 or bound >= 2**63:
        raise ValueError("The integral trace frame exceeds the exact coefficient range")
    odd = sum(1<<i for i,label in enumerate(labels) if shape[label][0])
    traces = np.asarray([[2*l+int(j==len(t)-1) for t in w for j,l in enumerate(t)] for w in words],
                        dtype=np.uint8)
    if traces.shape != (count,length):
        raise ValueError("The trace rows have inconsistent length")
    # Random choices only nominate coordinate functionals. A determinant of
    # the complete independently known dimension is required over the integers.
    rng = Random(47713)
    accepted = []
    seen = set()
    _,evaluate = backend()
    for _ in range(64):
        batch = []
        target = min(128, max(24, dimension-len(accepted)+8))
        for attempt in range(200*target):
            monomial = candidate(rng.choice(words), n, shape, rng)
            if monomial is not None and monomial not in seen:
                batch.append(monomial)
                seen.add(monomial)
                if len(batch) == target:
                    break
        if not batch:
            break
        coords = np.asarray(batch,dtype=np.uint8)
        evaluated = np.empty((len(batch),count),dtype=np.int64)
        if evaluate(n,length,count,len(batch),labels,odd,traces,coords,evaluated):
            raise ArithmeticError("The coefficient evaluator rejected the letter or trace ordering")
        values = accepted + evaluated.tolist()
        trial = nmod_mat(values,1000003).transpose()
        keep = pivots(trial)
        accepted = [values[j] for j in keep]
        if len(accepted) > dimension:
            raise ArithmeticError("Integral evaluations exceed the Weyl character dimension")
        if len(accepted) == dimension:
            matrix = fmpq_mat(accepted)
            selected = pivots(matrix)
            square = fmpq_mat([[row[j] for j in selected] for row in accepted])
            coordinates = square.solve(matrix)
            if len(selected)!=dimension or square*coordinates!=matrix:
                raise ArithmeticError("The rational trace coordinates fail reconstruction")
            return selected, [[str(x) for x in row] for row in coordinates.transpose().tolist()]
    raise ArithmeticError(("Integral functionals did not reach the character dimension",n,shape,len(accepted),dimension))
