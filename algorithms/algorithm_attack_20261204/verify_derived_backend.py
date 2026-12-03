#!/usr/bin/env python3
"""Check derived-letter traces and Q0 against the independent symbolic route."""
import argparse
import hashlib
import json
from pathlib import Path
import pickle
import sys
import time


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs',type=Path,required=True)
    p.add_argument('--library',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args();start=time.monotonic()
    sources=json.loads((args.inputs/'SOURCE_MANIFEST.json').read_text())
    for name,digest in sources.items():assert sha(args.inputs/name)==digest,name
    evidence=args.inputs/'g2_merged_product_evidence'
    hashes=json.loads((evidence/'SHA256SUMS.json').read_text())
    for name,digest in hashes.items():assert sha(evidence/name)==digest,name
    sys.path.insert(0,str(args.inputs/'runtime/work/sp3-native.nosync'))
    import g2_bmn_complex_v1 as base
    import numpy as np
    from derived_trace_backend import DerivedTraceBackend
    import derived_q0
    backend=DerivedTraceBackend(args.library)
    class Frame(base.native.Frame):
        def necklace_values(self,words):return backend.evaluate(self,words)
    manifest=json.loads((evidence/'frame_manifest.json').read_text());prime=manifest['prime']
    trace_records=[];canon_checks=0
    for spin,frames in sorted(manifest['frames'].items(),key=lambda item:int(item[0])):
        for degree,meta in sorted(frames.items(),key=lambda item:int(item[0])):
            frame=Frame(int(degree),meta['points'],meta['seed'],prime,k=meta['k'])
            frame.P=min(meta['points'],3)
            frame.L={letter:(odd,np.ascontiguousarray(values[:frame.P])) for letter,(odd,values) in frame.L.items()}
            frame.ncols=frame.P*frame.cpp;derived_q0.add_derived_letters(frame)
            raw=[]
            for fermions in range(frame.k+1):
                odd=tuple((3,4,5,10)[index%4] for index in range(fermions))
                raw.extend([(0,7)+odd,(8,)+odd+(6,),tuple(reversed((9,)+odd+(1,2)))])
            words=set(raw)
            for word in raw:
                sign,canon=derived_q0.canonical_trace(word)
                if sign:words.add(canon)
            expected=base.native.Frame.necklace_values(frame,words)
            actual=backend.evaluate(frame,words)
            for word in words:
                assert expected[word][1]==actual[word][1]
                assert np.array_equal(expected[word][0],actual[word][0]),(spin,degree,word)
            for word in raw:
                sign,canon=derived_q0.canonical_trace(word)
                if sign:assert np.array_equal(expected[word][0],sign*expected[canon][0]%prime)
                else:assert not np.any(expected[word][0])
                canon_checks+=1
            trace_records.append(dict(spin=int(spin),degree=int(degree),k=frame.k,words=len(words),
                                      coordinates=sum(value[0].size for value in actual.values())))
    q0_records=[]
    for spin in range(1,10):
        payload=pickle.loads((evidence/('s%d.pkl'%spin)).read_bytes())
        standard,compressed=[],[]
        for recipe in payload['probe_recipes']:
            source=base.hw_extremal.project({recipe:1},(spin,5,5,5),prime)
            image=base.native.sp_census.base.action_expr(source)
            standard.append({word:int(value)%prime for word,value in image.items() if value%prime})
            compressed.append(derived_q0.action(source,prime))
        coordinates=nonzero=0
        for probe in payload['probes']:
            meta=manifest['frames'][str(spin-1)][str(probe['degree'])]
            original=base.native.Frame(probe['degree'],meta['points'],meta['seed'],prime,k=meta['k'])
            for letter,(odd,value) in probe['letters'].items():
                assert original.L[letter][0]==odd
                assert np.array_equal(original.L[letter][1][:probe['points']],value)
            plain=base.native.Frame(probe['degree'],probe['points'],1,prime,k=probe['k'])
            plain.L=probe['letters']
            fast=Frame(probe['degree'],probe['points'],1,prime,k=probe['k'])
            fast.L={letter:(odd,value.copy()) for letter,(odd,value) in probe['letters'].items()}
            derived_q0.add_derived_letters(fast)
            conventional=[{word:value for word,value in expression.items()
                if sum(3<=letter<=5 for trace in word[1] for letter in trace)==probe['degree']} for expression in standard]
            compact=[{word:value for word,value in expression.items() if derived_q0.degree(word)==probe['degree']} for expression in compressed]
            expected=base.original_evaluate(conventional,plain)
            actual=base.original_evaluate(compact,fast)
            assert np.array_equal(expected,probe['values'])
            assert np.array_equal(actual,expected),(spin,probe['degree'])
            coordinates+=actual.size;nonzero+=int(np.count_nonzero(actual))
        q0_records.append(dict(spin=spin,recipes=len(standard),coordinates=coordinates,nonzero_coordinates=nonzero))
    result=dict(status='all_derived_matrix_and_independent_symbolic_Q0_controls_passed',
                trace_frames=len(trace_records),trace_coordinates=sum(row['coordinates'] for row in trace_records),
                canonical_reversal_rotation_identities=canon_checks,
                independent_symbolic_Q0_recipes=sum(row['recipes'] for row in q0_records),
                independent_symbolic_Q0_probe_coordinates=sum(row['coordinates'] for row in q0_records),
                trace_records=trace_records,Q0_records=q0_records,
                source_manifest_sha256=sha(args.inputs/'SOURCE_MANIFEST.json'),
                kernel_sha256=sha(Path(__file__).with_name('trace_values_derived.cpp')),
                bridge_sha256=sha(Path(__file__).with_name('derived_trace_backend.py')),
                derived_Q0_sha256=sha(Path(__file__).with_name('derived_q0.py')),
                library_sha256=sha(args.library),code_sha256=sha(__file__),wall_seconds=time.monotonic()-start,
                arithmetic_bound='49*924*(1000003-1)^2 < 2^63',
                no_production_search_speedup_claim=True)
    args.out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps({key:value for key,value in result.items() if key not in ('trace_records','Q0_records')}),flush=True)


if __name__=='__main__':main()
