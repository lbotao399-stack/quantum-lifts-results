"""Rebuild both uncontracted source polynomials from the public 6139-term R-007 input."""
import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import pickle
import sys

from shared_targets import read,write


def verify(repository,package,engine):
    sys.path.insert(0,str(package/"runtime/work/sp3-native.nosync"))
    import sp_environment
    from su_quantum_integer_v1 import act,reference
    from su_trace_adapter_v1 import canonical

    public = repository/"algorithms/dual_singlets_20261118/taylor_hooks/su3_bmn_sources/dmk_o330_hw.json.gz"
    if sha256(public.read_bytes()).hexdigest()!="4851566419959aff9d78eb78fcf09c48c84fed4d534fd9a4a1da59651000ebe3":
        raise ValueError("The public rational R-007 source changed")
    letters = [(0,0,(i,)) for i in range(3)]+[(0,0,(1,2)),(0,0,(0,2)),(0,0,(0,1))]
    expression = defaultdict(Fraction)
    terms = read(public)["terms"]
    for coefficient,traces in terms:
        signs = sum(i==4 for trace in traces for i in trace)
        word = tuple(tuple(letters[i] for i in trace) for trace in traces)
        expression[word] += (-1)**signs*Fraction(coefficient)
    source = canonical(expression)
    record = read(package/"quantum_source/result.json")
    pin = sha256(pickle.dumps({"expression":source},protocol=4)).hexdigest()
    if pin!=record["source_sha256"] or len(source)!=len(terms):
        raise ArithmeticError("The native trace representative differs from the original")
    images = []
    for order in (1,2):
        result = act(source,order,3) if engine=="native" else reference(source,order,3)
        name = f"Q{order}.json.gz"
        stored = package/"quantum_source"/name
        if sha256(stored.read_bytes()).hexdigest()!=record["files"][name]:
            raise ValueError("The original quantum-image packet changed")
        expected = read(stored)["terms"]
        if len(expected)!=len(result):
            raise ArithmeticError("The number of distinct native trace terms differs")
        for coefficient,traces in expected:
            word = tuple(tuple((u,v,tuple(f)) for u,v,f in trace) for trace in traces)
            if result.pop(word,None)!=Fraction(coefficient):
                raise ArithmeticError("A native signed trace coefficient differs")
        if result:
            raise ArithmeticError("Unaccounted native trace terms")
        images.append({"order":order,"exact_coefficients":len(expected),"original_packet_sha256":record["files"][name]})
        print(engine,order,len(expected),flush=True)
    return {"method":engine,"native_source_terms":len(source),"native_source_sha256":pin,"images":images}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--package",type=Path,required=True)
    p.add_argument("--engine",choices=("native","trace"),required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    write(a.out,verify(a.repository,a.package,a.engine))
