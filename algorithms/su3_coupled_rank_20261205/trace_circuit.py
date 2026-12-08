"""Evaluate a linear combination of native cyclic traces without forming its word-by-point array."""
import ctypes
from pathlib import Path

import numpy as np


def pointer(array):
    return ctypes.c_void_p(array.ctypes.data)


class FrameEvaluator:
    def __init__(self, frame, library):
        if frame.N != 3 or frame.group != "SU" or len(frame.degrees) != 1:
            raise ValueError("Expected a three-colour frame of a single exterior degree")
        self.native = ctypes.CDLL(str(Path(library).resolve()))
        self.native.trace_circuit.argtypes = ([ctypes.c_int] * 6 + [ctypes.c_void_p] * 4
                                              + [ctypes.c_int] + [ctypes.c_void_p] * 5)
        self.native.trace_circuit.restype = ctypes.c_int
        self.native.trace_circuit_error.restype = ctypes.c_char_p
        self.frame = frame
        self.pitch = (frame.P+7)//8*8
        self.ids = {letter: j for j, letter in enumerate(sorted(frame.L), 1)}
        self.parity = np.zeros(len(self.ids)+1, dtype=np.int32)
        self.kinds = np.zeros_like(self.parity)
        self.offsets = np.zeros_like(self.parity)
        size = 0
        for (a,b,theta), j in self.ids.items():
            self.parity[j] = frame.L[a,b,theta][0]
            self.kinds[j] = 16*len(theta)+a+b
            self.offsets[j] = size
            size += 9*(frame.k if self.parity[j] else 1)
        self.matrices = np.zeros((size,self.pitch), dtype=np.float64)
        for letter,j in self.ids.items():
            _, values = frame.L[letter]
            entries = values.reshape(frame.P,-1).T
            converted = (entries+frame.p//2) % frame.p-frame.p//2
            self.matrices[self.offsets[j]:self.offsets[j]+len(entries),:frame.P] = converted

    def evaluate(self, expression):
        encoded = bytearray()
        offsets = [0]
        coefficients = []
        for word, c in expression.items():
            for trace in word:
                encoded.extend(self.ids[l] for l in trace)
                encoded.append(0)
            offsets.append(len(encoded))
            coefficients.append(int(c) % self.frame.p)
        return self.evaluate_bytes(np.asarray(offsets,dtype=np.int64),
                                   np.frombuffer(encoded,dtype=np.uint8),
                                   np.asarray(coefficients,dtype=np.int64))

    def project(self, expression, sector, derivatives):
        """Apply the pinned highest-weight projector and consume its original encoded output."""
        if not expression:
            return self.evaluate({})
        import native_su_projection_v1 as projection
        letters, ids, data = projection.alphabet(derivatives)
        encoded = bytearray()
        starts, coefficients = [0], []
        for word,c in expression.items():
            for trace in word:
                encoded.extend(ids[l] for l in trace)
                encoded.append(0)
            starts.append(len(encoded))
            coefficients.append(int(c) % self.frame.p)
        raw = np.frombuffer(encoded,dtype=np.uint8)
        starts = np.asarray(starts,dtype=np.uint64)
        values = np.asarray(coefficients,dtype=np.int64)
        weights = np.asarray(sector,dtype=np.int32)
        ptr = ctypes.POINTER
        lib = projection._lib
        count = lib.full_projection(
            self.frame.p,len(letters),data.ctypes.data_as(ptr(ctypes.c_int)),
            weights.ctypes.data_as(ptr(ctypes.c_int)),len(values),starts.ctypes.data_as(ptr(ctypes.c_uint64)),
            raw.ctypes.data_as(ptr(ctypes.c_ubyte)),values.ctypes.data_as(ptr(ctypes.c_int64)))
        if count < 0:
            raise ArithmeticError(lib.full_projection_error().decode())
        output = np.empty(lib.full_projection_size(),dtype=np.uint8)
        offsets = np.empty(count+1,dtype=np.uint64)
        coefficients = np.empty(count,dtype=np.int64)
        lib.full_projection_copy(output.ctypes.data_as(ptr(ctypes.c_ubyte)),
                                 offsets.ctypes.data_as(ptr(ctypes.c_uint64)),
                                 coefficients.ctypes.data_as(ptr(ctypes.c_int64)))
        # Zero is a trace delimiter. 255 marks letters absent from the native frame.
        if len(self.ids) >= 255:
            raise ValueError("Frame letter encoding exhausted")
        translation = np.array([0]+[self.ids.get(l,255) for l in letters],dtype=np.uint8)
        return self.evaluate_bytes(offsets.view(np.int64),translation[output],coefficients)

    def evaluate_bytes(self, offsets, encoded, coefficients):
        frame = self.frame
        if (offsets.dtype!=np.int64 or coefficients.dtype!=np.int64 or encoded.dtype!=np.uint8
                or not all(v.ndim==1 and v.flags.c_contiguous for v in (offsets,encoded,coefficients))
                or len(offsets)!=len(coefficients)+1 or offsets[0]!=0 or offsets[-1]!=len(encoded)
                or np.any(np.diff(offsets)<=0)):
            raise ValueError("Invalid encoded expression")
        result = np.empty(frame.ncols,dtype=np.uint32)
        statistics = np.zeros(4,dtype=np.int64)
        status = self.native.trace_circuit(
            frame.p,frame.degrees[0],frame.k,frame.P,self.pitch,len(self.ids),
            pointer(self.parity),pointer(self.kinds),pointer(self.offsets),pointer(self.matrices),
            len(coefficients),pointer(offsets),pointer(encoded),pointer(coefficients),
            pointer(result),pointer(statistics))
        if status:
            raise ArithmeticError(self.native.trace_circuit_error().decode())
        return result, statistics
