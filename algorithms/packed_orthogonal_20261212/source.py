"""Exact restricted action and full symmetry reconstruction."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from math import lcm
import ctypes as c
from collections import Counter

def run(basis,selected,dual,path):
    import mixed_incoming as m
    from orthogonal_glueball_first_pair import GHOSTS, PHI, orientations
    from rank_four_lowered_replay import terminal
    from orthogonal_glueball_third_pair import encode
    data=[];labels=[]
    def add(w,column,s):
        v=bytes(x for tr in w for x in (len(tr),*tr))
        data.append(bytes([len(v)])+v+bytes(31-len(v)))
        labels.extend([column,s])
    for n,j in enumerate(selected):
        seen=set()
        for t in product(*(orientations(tuple(q for x,q in zip(f,GHOSTS+PHI) for _ in range(x))) for f in basis[j])):
            sign,mon=m.so_canon(t)
            if sign and mon not in seen:
                seen.add(mon)
                s,k=terminal(mon);assert k==basis[j] and s
                add(encode(mon),n,s)
    mult=lcm(*(F(v).denominator for w,v in dual['scores']))
    for w,v in dual['scores']:
        add(w,len(selected),int(mult*F(v)))
    fn=c.CDLL(str(Path(__file__).with_name('libaction.so'))).contraction
    fn.restype=None
    result=(c.c_longlong*36)()
    fn(len(data),b''.join(data),(c.c_longlong*len(labels))(*labels),result,bytes(path))
    vals=[F(a,b) for a,b in zip(result[:32:2],result[1:32:2])]
    assert not any(vals[len(selected)+1:])
    return vals[:len(selected)],-vals[len(selected)]/mult,list(result[32:]),mult
