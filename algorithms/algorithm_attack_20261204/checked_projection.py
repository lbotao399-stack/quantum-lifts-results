"""Proof-carrying modular projector; verification preserves the original recipe.

The C++ producer is not trusted to compute the rational projector correctly.
Python checks highest weight and the complete lowering-image identity. In the
degree-at-most-15 semisimple flavour representation these characterize exactly
the reduction of the prescribed rational singlet projector.
"""
from collections import defaultdict
import ctypes
import hashlib
import numpy as np


class CheckedProjection:
    def __init__(self, library):
        import native_bmn_projection_v1 as native
        import hw_extremal
        self.native,self.root=native,hw_extremal
        lib=ctypes.CDLL(str(library))
        integer=ctypes.POINTER(ctypes.c_int)
        offsets=ctypes.POINTER(ctypes.c_uint64)
        byte=ctypes.POINTER(ctypes.c_ubyte)
        values=ctypes.POINTER(ctypes.c_int64)
        lib.full_projection.argtypes=[ctypes.c_int,ctypes.c_int,integer,integer,ctypes.c_int,offsets,byte,values]
        lib.full_projection.restype=ctypes.c_int
        lib.full_projection_error.restype=ctypes.c_char_p
        lib.full_projection_size.restype=ctypes.c_uint64
        lib.full_projection_copy.argtypes=[byte,offsets,values]
        lib.projection_witness_select.argtypes=[ctypes.c_int]
        lib.projection_witness_select.restype=ctypes.c_int
        lib.projection_witness_size.restype=ctypes.c_uint64
        lib.projection_witness_copy.argtypes=[byte,offsets,values]
        native.LIBRARY=lib
        self.library=lib

    def witness(self,index,prime):
        count=self.library.projection_witness_select(index)
        assert count>=0
        raw=np.empty(self.library.projection_witness_size(),dtype=np.uint8)
        offsets=np.empty(count+1,dtype=np.uint64)
        coefficients=np.empty(count,dtype=np.int64)
        self.library.projection_witness_copy(raw.ctypes.data_as(ctypes.POINTER(ctypes.c_ubyte)),
            offsets.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64)),coefficients.ctypes.data_as(ctypes.POINTER(ctypes.c_int64)))
        data=raw.tobytes()
        digest=hashlib.sha256(data+offsets.astype('<u8').tobytes()+coefficients.astype('<i8').tobytes()).hexdigest()
        result={}
        for row,coefficient in enumerate(coefficients):
            encoded=data[int(offsets[row]):int(offsets[row+1])]
            traces=tuple(tuple(letter-1 for letter in trace) for trace in encoded[:-1].split(b'\0'))
            middle_duals=sum(trace.count(4) for trace in traces)
            result[(),traces]=int(coefficient)*(-1 if middle_duals%2 else 1)%prime
        return result,digest

    @staticmethod
    def sector(word):
        assert not word[0]
        count=[0]*7
        for trace in word[1]:
            for letter in trace:
                assert 0<=letter<=6
                count[letter]+=1
        fermions=sum(count[3:6])
        return (fermions+2*count[6],)+tuple(count[index]+fermions-count[3+index]+count[6] for index in range(3))

    def project(self,expression,sector,prime):
        assert tuple(sector[1:])==(5,5,5) and prime==1000003
        assert all(self.sector(word)==tuple(sector) for word in expression)
        result=self.native.project(expression,sector,prime)
        assert all(self.sector(word)==tuple(sector) for word in result)
        assert not self.root.action(result,0,1,prime)
        assert not self.root.action(result,1,2,prime)
        residual=defaultdict(int,expression)
        digests=[]
        witness_terms=0
        for index,(row,column) in enumerate(((1,2),(0,2),(0,1))):
            witness,digest=self.witness(index,prime)
            digests.append(digest)
            witness_terms+=len(witness)
            expected=list(sector);expected[row+1]+=1;expected[column+1]-=1
            assert all(self.sector(word)==tuple(expected) for word in witness)
            for word,coefficient in self.root.action(witness,column,row,prime).items():
                residual[word]+=coefficient
        # The full-letter producer has an additional dotted-spin factor. It is
        # the identity on this BMN alphabet; reject any hidden spin witness.
        spin_witness,_=self.witness(3,prime)
        assert not spin_witness
        for word,coefficient in result.items():
            residual[word]-=coefficient
        assert not any(coefficient%prime for coefficient in residual.values())
        return result,dict(witness_sha256=hashlib.sha256(''.join(digests).encode()).hexdigest(),
                           lowering_witness_terms=witness_terms,raising_equations=2,
                           telescoping_identity_checked=True,original_rational_recipe_preserved=True)
