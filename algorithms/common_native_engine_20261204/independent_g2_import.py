#!/usr/bin/env python3
"""Independent rational polynomial/frame verification of the G2 import.

Imports the separate permutation/weight-DP verifier, not the engine, original
projector, native differential, or exterior-algebra production evaluator.
"""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import hashlib,json,time
import independent_review as independent

HERE=Path(__file__).resolve().parent

def expression(raw):
    result={}
    for (paths,traces),n,d in raw:
        assert not paths
        result[tuple(tuple(tr) for tr in traces)]=Fraction(n,d)
    return result

def main():
    started=time.monotonic();path=HERE/'G2-endpoint-import.json';raw=json.loads(path.read_text())
    data=json.loads((HERE/'gauge-data.json').read_text())['G2']
    source=list(map(expression,raw['source_basis']));target=list(map(expression,raw['target_basis']))
    assert len(source)==10 and len(target)==82
    images=[independent.classical(e) for e in source]
    assert all(not independent.classical(e) for e in images)
    characters=independent.IndependentCharacter(data)
    dimensions={s:{d:n for d,n in characters.highest((5,5,5),s).items() if n} for s in [8,9,10]}
    assert sum(dimensions[8].values())==82 and sum(dimensions[9].values())==10 and not dimensions[10]
    reference=[[Fraction(n,d) for n,d in row] for row in raw['rational_target_minor']]
    columns=[];q_checks=0
    for record in raw['rational_target_frames']:
        degree=record['degree']
        parts=[{w:n for w,n in e.items() if sum(independent.odd(l) for tr in w for l in tr)==degree} for e in target]
        image_parts=[{w:n for w,n in e.items() if sum(independent.odd(l) for tr in w for l in tr)==degree} for e in images]
        for seed in record['seeds']:
            frame=independent.PermutationEvaluation(data,degree,seed)
            values=[frame.expression(e) for e in parts]
            for i,e in enumerate(image_parts):assert frame.expression(e)==values[i];q_checks+=1
            columns.append(values)
    matrix=list(map(list,zip(*columns)));assert matrix==reference
    determinant=independent.determinant(matrix);assert str(determinant)==raw['rational_target_minor_determinant'] and determinant
    result=dict(passed=True,independent_character_dimensions={str(s):{str(d):n for d,n in ds.items()} for s,ds in dimensions.items()},
        all_rational_frame_entries_rebuilt=82*82,all_source_map_frame_coordinates_rebuilt=q_checks,
        native_nilpotence_on_all10_sources=True,exact_target_frame_determinant=str(determinant),
        independent_kernel='Explicit odd-slot permutation and ordinary integer matrix traces; direct weight-space symmetric/exterior character count; Fraction elimination.',
        input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),seconds=time.monotonic()-started)
    (HERE/'independent-g2-import.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='exact_target_frame_determinant'}),flush=True)

if __name__=='__main__':main()
