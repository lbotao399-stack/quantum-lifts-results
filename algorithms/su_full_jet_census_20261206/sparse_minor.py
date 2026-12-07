"""Find the canonical rank minor by column operations over the existing certificate prime."""
from array import array
import ctypes
from functools import cache
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


@cache
def backend():
    directory = TemporaryDirectory()
    library = Path(directory.name)/"sparse_minor.so"
    subprocess.run(["c++","-O3","-std=c++17","-shared","-fPIC",
                    str(Path(__file__).with_suffix(".cpp")),"-o",str(library)],check=True)
    routine = ctypes.CDLL(str(library)).sparse_minor
    integers = np.ctypeslib.ndpointer(dtype=np.intc,flags="C_CONTIGUOUS")
    routine.argtypes = [ctypes.c_int]*3 + [integers]*6
    routine.restype = ctypes.c_int
    return directory,routine


def minor(height, columns):
    offsets, indices, values = array("i",[0]), array("i"), array("i")
    for column in columns:
        for row,value in column.items():
            if value:
                indices.append(row)
                values.append(value)
        offsets.append(len(indices))
    return compressed_minor(height, np.frombuffer(offsets, dtype=np.intc),
                            np.frombuffer(indices, dtype=np.intc), np.frombuffer(values, dtype=np.intc))


def compressed_minor(height, offsets, indices, values):
    width = len(offsets) - 1
    if len(indices) != len(values) or len(indices) >= 2**31 or not 0 <= width < 2**31:
        raise ValueError("Invalid compressed-column dimensions")
    rows = np.empty(min(height,width),dtype=np.intc)
    selected = np.empty_like(rows)
    determinant = np.zeros(1,dtype=np.intc)
    _, routine = backend()
    rank = routine(height,width,len(indices),offsets,indices,values,rows,selected,determinant)
    if rank == -2:
        raise MemoryError("The sparse elimination workspace exhausted memory")
    if rank < 0 or not determinant[0]:
        raise ArithmeticError("Invalid sparse native differential or determinant")
    return dict(rows=rows[:rank].tolist(),columns=selected[:rank].tolist(),determinant=int(determinant[0]))
