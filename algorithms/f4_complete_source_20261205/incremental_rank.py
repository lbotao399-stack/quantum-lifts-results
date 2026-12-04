"""Restartable exact row-basis construction, retaining every native coordinate.

Binary64 matrix products here sum at most 3720 products of residues below
1009, hence every partial integer sum is at most 3720*1008**2 < 2**53.
No eigenvalue, numerical tolerance or floating rank criterion is used.
"""
import ctypes
from pathlib import Path
import numpy as np


class IncrementalRank:
    def __init__(self, columns, library):
        self.columns=columns
        self.basis=np.zeros((0,columns),dtype=np.float64)
        self.pivots=[];self.selected=[]
        self.lib=ctypes.CDLL(str(Path(library).resolve()))
        self.lib.f4_rref_1009.argtypes=[ctypes.POINTER(ctypes.c_uint16),ctypes.c_int,ctypes.c_int,
                                      ctypes.POINTER(ctypes.c_int),ctypes.POINTER(ctypes.c_int)]
        self.lib.f4_rref_1009.restype=ctypes.c_int

    def add(self, values, origins):
        if len(values)!=len(origins):raise ValueError('one native origin per row')
        if self.basis.shape[0]>3720:raise ArithmeticError('native dimension exceeded')
        values=np.asarray(values,dtype=np.float64)
        if self.pivots:
            values=np.remainder(values-values[:,self.pivots]@self.basis,1009)
            if np.any(values[:,self.pivots]):raise ArithmeticError('old pivots not removed')
        block=np.ascontiguousarray(values,dtype=np.uint16)
        pivots=(ctypes.c_int*len(values))(); order=(ctypes.c_int*len(values))()
        rank=self.lib.f4_rref_1009(block.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),
                                 len(values),self.columns,pivots,order)
        if not rank:return 0
        fresh=np.asarray(block[:rank],dtype=np.float64)
        new_pivots=[int(pivots[i]) for i in range(rank)]
        if self.pivots:
            self.basis=np.remainder(self.basis-self.basis[:,new_pivots]@fresh,1009)
        self.basis=np.concatenate((self.basis,fresh),axis=0)
        self.pivots+=new_pivots
        self.selected += [int(origins[int(order[i])]) for i in range(rank)]
        if not np.array_equal(self.basis[:,self.pivots],np.eye(len(self.pivots))):
            raise ArithmeticError('exact pivot identity failed')
        if len(self.pivots)>3720:raise ArithmeticError('character upper bound exceeded')
        return rank

    def save(self,path):
        path=Path(path);temporary=path.with_suffix('.writing.npz')
        np.savez_compressed(temporary,basis=self.basis.astype(np.uint16),
                            pivots=np.asarray(self.pivots,dtype=np.uint16),
                            selected=np.asarray(self.selected,dtype=np.uint32))
        temporary.replace(path)

    def load(self,path):
        value=np.load(path,allow_pickle=False)
        self.basis=np.asarray(value['basis'],dtype=np.float64)
        self.pivots=list(map(int,value['pivots']));self.selected=list(map(int,value['selected']))
        if self.basis.shape != (len(self.pivots),self.columns):raise ValueError('bad rank checkpoint shape')
        if not np.array_equal(self.basis[:,self.pivots],np.eye(len(self.pivots))):
            raise ValueError('bad saved pivot identity')
