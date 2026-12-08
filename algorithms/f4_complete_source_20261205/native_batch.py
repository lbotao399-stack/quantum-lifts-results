"""Exact native C++ word cache for the complete batched contraction oracle."""
import ctypes
from pathlib import Path
import numpy as np
from batched_trace import BatchedGradient


class NativeBatch(BatchedGradient):
    def __init__(self, seeds, prime, library, cache_size=24000):
        super().__init__(seeds, prime, cache_size=1024)
        self.library=ctypes.CDLL(str(Path(library).resolve()))
        lib=self.library
        lib.f4_words_new.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.POINTER(ctypes.c_uint16),ctypes.c_uint64]
        lib.f4_words_new.restype=ctypes.c_void_p
        lib.f4_words_eval.argtypes=[ctypes.c_void_p,ctypes.c_uint32,ctypes.c_int,ctypes.c_uint16]
        lib.f4_words_eval.restype=ctypes.POINTER(ctypes.c_uint16)
        lib.f4_words_stats.argtypes=[ctypes.c_void_p,ctypes.POINTER(ctypes.c_uint64)]
        lib.f4_words_free.argtypes=[ctypes.c_void_p]
        first=np.ascontiguousarray(self.first,dtype=np.uint16)
        self.context=lib.f4_words_new(len(self.seeds),prime,first.ctypes.data_as(ctypes.POINTER(ctypes.c_uint16)),cache_size)
        if not self.context: raise ArithmeticError('native word context failed')
        original_word=self.word
        def word(tokens,mask):
            if any(len(t)!=1 for t in tokens): raise ValueError('one index per even first jet required')
            sequence=sum(token[0]<<(2*i) for i,token in enumerate(tokens))
            pointer=lib.f4_words_eval(self.context,sequence,len(tokens),mask)
            if not pointer: raise ArithmeticError('native word evaluation failed')
            # Copy before another top-level call may clear the bounded cache.
            return np.ctypeslib.as_array(pointer,shape=(len(self.seeds)*676,)).reshape(self.shape).astype(np.float64)
        self.word=word
        # The inherited even_traces closure captured the original Python word
        # closure. Replace it explicitly so every unmarked factor also uses
        # the same full native C++ cache.
        from functools import lru_cache
        from batched_trace import literal_trace
        @lru_cache(maxsize=16000)
        def even_traces(groups,mask):
            if not groups:return np.full(len(self.seeds),int(mask==0),dtype=np.float64)
            if len(groups)==1:return np.trace(word(groups[0],mask),axis1=1,axis2=2)%prime
            counts=tuple(sum(token.count(group) for token in groups[0]) for group in range(4))
            value=np.zeros(len(self.seeds),dtype=np.float64)
            for first_mask,rest_mask,phase in literal_trace.splits(mask,counts):
                left=np.trace(word(groups[0],first_mask),axis1=1,axis2=2)%prime
                value=(value+phase*left*even_traces(groups[1:],rest_mask))%prime
            return value
        self.even_traces=even_traces
        original_word.cache_clear()

    def stats(self):
        output=(ctypes.c_uint64*4)();self.library.f4_words_stats(self.context,output)
        return dict(zip(('calls','misses','cache_entries','cache_resets'),map(int,output)))

    def close(self):
        if self.context:
            self.library.f4_words_free(self.context);self.context=None

    def __del__(self):
        if getattr(self,'context',None):self.close()
