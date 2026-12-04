#!/usr/bin/env python3
"""Verify every exported formal cochain with a separate literal differential.

The checker uses the repository's independent Taylor splitter and signed
dihedral canonicalizer, not the construction differential or canonicalizer.
Character arithmetic and finite-field rank arithmetic remain shared inputs.
"""
import argparse
import gzip
import json
from pathlib import Path
import pickle
import sys
import time

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"algorithms/native_solver_20261204"))
import sp3_native as native
from sp3_verify import canonical_literal,q_literal,raising_literal


def verify(work,output,lengths):
    start=time.monotonic_ns()
    records=[]
    for length in lengths:
        path=work/f"formal-Y{length}.pkl.gz"
        data=pickle.loads(gzip.decompress(path.read_bytes()))
        words=set()
        for row,image in zip(data["rows"],data["images"]):
            assert q_literal(row)==image
            assert not q_literal(image)
            assert all(not raising_literal(row,i) for i in (1,2,3))
            words.update(row)
        for word in words:
            assert canonical_literal(word)==(1,word)
            assert sum(map(len,word))==length
            weight=[0]*5
            for trace in word:
                for a,b,theta in trace:
                    assert a+b+len(theta)>0
                    weight[0]+=a
                    weight[1]+=b
                    for i in theta:
                        weight[i+2]+=1
            assert tuple(weight)==data["weight"]
        independent_dimension=sum(native.dimensions(data["weight"],length,length).values())
        assert independent_dimension==len(data["rows"])
        minor,_,_=native.formal_rank(data["rows"],1000003)
        assert minor["rank"]==independent_dimension
        record=dict(length=length,complete_dimension=independent_dimension,
                    independent_differential_columns=len(data["rows"]),
                    independent_nilpotence_columns=len(data["rows"]),
                    all_three_exact_raising_equations=True,
                    independent_canonical_words=len(words),
                    source_sha256=native.sha256(path),
                    independence_determinant=minor["determinant"],prime=1000003)
        records.append(record)
        print(json.dumps(record),flush=True)
    ranks={length:json.loads((work/f"formal-rank-Y{length}.json").read_text())
           for length in lengths if (work/f"formal-rank-Y{length}.json").exists()}
    decisions=[]
    for length in lengths:
        if length-1 in ranks and length in ranks:
            dim=next(r["complete_dimension"] for r in records if r["length"]==length)
            total=ranks[length-1]["rank"]+ranks[length]["rank"]
            assert total<=dim
            if total==dim:
                decisions.append(dict(length=length,incoming_rank=ranks[length-1]["rank"],
                                      outgoing_rank=ranks[length]["rank"],
                                      rational_cohomology_dimension=0,
                                      proof="Nonzero modular minors plus independent literal nilpotence saturate the complete rational dimension."))
    receipt=dict(passed=True,scope="Complete formal spaces and literal maps only; no finite-rank primitive claim",
                 records=records,exact_acyclic_sectors=decisions,
                 independent_code_sha256=native.sha256(ROOT/"algorithms/native_solver_20261204/sp3_verify.py"),
                 checker_sha256=native.sha256(__file__),elapsed_ns=time.monotonic_ns()-start)
    native.save_json(output,receipt)
    return receipt


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--lengths",type=int,nargs="+",default=[10,11,12,13])
    args=parser.parse_args()
    verify(args.work,args.output,args.lengths)
