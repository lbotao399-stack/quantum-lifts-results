#!/usr/bin/env python3
"""Compare every coordinate of systematic trace/exterior controls with NumPy."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs',type=Path,required=True)
    p.add_argument('--library',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    start=time.monotonic()
    sources=json.loads((args.inputs/'SOURCE_MANIFEST.json').read_text())
    for name,digest in sources.items():
        assert sha(args.inputs/name)==digest,name
    sys.path.insert(0,str(args.inputs/'runtime/work/sp3-native.nosync'))
    import g2_bmn_complex_v1 as base
    import numpy as np
    from independent_trace_backend import TraceBackend
    native=TraceBackend(args.library)
    evidence=args.inputs/'g2_merged_product_evidence'
    hashes=json.loads((evidence/'SHA256SUMS.json').read_text())
    assert sha(evidence/'frame_manifest.json')==hashes['frame_manifest.json']
    manifest=json.loads((evidence/'frame_manifest.json').read_text())
    records=[]
    for spin,frames in sorted(manifest['frames'].items(),key=lambda item:int(item[0])):
        for degree,meta in sorted(frames.items(),key=lambda item:int(item[0])):
            frame=base.native.Frame(int(degree),meta['points'],meta['seed'],manifest['prime'],k=meta['k'])
            frame.P=min(meta['points'],3)
            frame.L={letter:(odd,np.ascontiguousarray(values[:frame.P])) for letter,(odd,values) in frame.L.items()}
            frame.ncols=frame.P*frame.cpp
            words=[]
            for fermions in range(frame.k+1):
                odd=tuple(3+index%3 for index in range(fermions))
                words.extend([(0,1)+odd,(2,)+odd+(6,),tuple(reversed((0,)+odd+(1,)))])
            words=sorted(set(words))
            before=time.monotonic();expected=frame.necklace_values(words);numpy_seconds=time.monotonic()-before
            before=time.monotonic();actual=native.evaluate(frame,words);cpp_seconds=time.monotonic()-before
            assert expected.keys()==actual.keys()
            for word in words:
                assert expected[word][1]==actual[word][1]
                assert np.array_equal(expected[word][0],actual[word][0]),(spin,degree,word)
            records.append(dict(spin=int(spin),frame_degree=int(degree),k=frame.k,points=frame.P,
                                distinct_words=len(words),compared_coordinates=sum(value[0].size for value in expected.values()),
                                numpy_seconds=numpy_seconds,cpp_seconds=cpp_seconds))
    result=dict(status='all_systematic_trace_coordinates_equal',records=records,
                frames=len(records),compared_coordinates=sum(row['compared_coordinates'] for row in records),
                numpy_seconds=sum(row['numpy_seconds'] for row in records),cpp_seconds=sum(row['cpp_seconds'] for row in records),
                source_manifest_sha256=sha(args.inputs/'SOURCE_MANIFEST.json'),
                cpp_source_sha256=sha(Path(__file__).with_name('trace_values_independent.cpp')),
                bridge_sha256=sha(Path(__file__).with_name('independent_trace_backend.py')),
                library_sha256=sha(args.library),code_sha256=sha(__file__),wall_seconds=time.monotonic()-start,
                arithmetic='signed int64 residues; every matrix/exterior/final-trace accumulation bounded by 12*49*(1000003-1)^2 < 2^63; no floating arithmetic',
                no_production_search_speedup_claim=True)
    args.out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='records'}),flush=True)


if __name__=='__main__':
    main()
