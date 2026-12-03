"""Thin ctypes bridge for the independent integer matrix/exterior kernel."""
import ctypes
import math
import numpy as np


class DerivedTraceBackend:
    def __init__(self, path):
        self.library = ctypes.CDLL(str(path))
        integer = ctypes.POINTER(ctypes.c_int64)
        byte = ctypes.POINTER(ctypes.c_uint8)
        self.library.derived_trace_values.argtypes = [ctypes.c_int]*4+[ctypes.POINTER(ctypes.c_int),integer,integer,integer,byte,integer,integer]
        self.library.derived_trace_values.restype = ctypes.c_int
        self.library.derived_trace_error.restype = ctypes.c_char_p

    def evaluate(self, frame, necklaces):
        words = sorted(set(necklaces))
        if not words:
            return {}
        assert frame.p == 1000003 and 0 <= frame.k <= 12
        if not hasattr(frame, '_derived_trace_letters'):
            offsets, matrices = [0], []
            for letter in range(len(frame.L)):
                odd, values = frame.L[letter]
                assert odd in (0,1)
                assert values.shape == (frame.P,frame.k if odd else 1,7,7)
                assert values.dtype == np.int64 and np.all((values>=0)&(values<frame.p))
                matrices.append(values.reshape(-1))
                offsets.append(offsets[-1]+values.size)
            frame._derived_trace_letters = np.asarray(offsets,dtype=np.int64),np.concatenate(matrices)
        letter_offsets, letters = frame._derived_trace_letters
        word_offsets, encoded, output_offsets, degrees = [0],bytearray(),[0],[]
        for word in words:
            assert len(word)>=2 and all(letter in frame.L for letter in word)
            encoded.extend(word)
            word_offsets.append(len(encoded))
            degree = sum(frame.L[letter][0] for letter in word)
            assert degree <= frame.k
            degrees.append(degree)
            output_offsets.append(output_offsets[-1]+frame.P*math.comb(frame.k,degree))
        word_offsets=np.asarray(word_offsets,dtype=np.int64)
        encoded=np.frombuffer(bytes(encoded),dtype=np.uint8)
        output_offsets=np.asarray(output_offsets,dtype=np.int64)
        output=np.empty(int(output_offsets[-1]),dtype=np.int64)
        pointer=lambda array:array.ctypes.data_as(ctypes.POINTER(ctypes.c_int64))
        parities=np.asarray([frame.L[letter][0] for letter in range(len(frame.L))],dtype=np.int32)
        status=self.library.derived_trace_values(frame.P,frame.k,len(words),len(frame.L),parities.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            pointer(letter_offsets),pointer(letters),pointer(word_offsets),
            encoded.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),pointer(output_offsets),pointer(output))
        assert status==0,self.library.derived_trace_error().decode()
        # Each cached trace owns its storage: a small surviving slice must not
        # keep the entire batch output alive after LRU eviction.
        return {word:(output[output_offsets[index]:output_offsets[index+1]].reshape(frame.P,-1).copy(),degrees[index])
                for index,word in enumerate(words)}
