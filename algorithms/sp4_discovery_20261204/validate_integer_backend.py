#!/usr/bin/env python3
"""Complete old-prime comparison and deliberately corrupted identity control."""
import argparse
from collections import defaultdict
from pathlib import Path
import time
from construct_omega import load,decode,output,native,blocks
from integer_word_zero import certify_zero

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--formal-workdir',type=Path,required=True);p.add_argument('--frame-workdir',type=Path,required=True)
p.add_argument('--output-workdir',type=Path,required=True);a=p.parse_args();a.output_workdir.mkdir(parents=True,exist_ok=True)
polys=decode(load(a.formal_workdir/'formal_length11.json.gz')['basis'])
groups=defaultdict(list)
for row in polys:
    keys={blocks.skeleton(w) for w in row};assert len(keys)==1;groups[keys.pop()].append(row)
first=groups[sorted(groups)[0]]
frame=load(a.frame_workdir/'frame_length11_block0.json')
prior=load(a.frame_workdir/'identities_block0.json.gz');relations=decode(prior['polynomials'])
start=time.process_time();proof=certify_zero(relations,4,11,4,frame,a.output_workdir,label='complete first Sp4 source-block control')
assert proof['passed']
assert proof['integer_absolute_bound']==prior['proof']['integer_absolute_bound']
assert proof['checks']==prior['proof']['checks']
corrupted=[dict(row) for row in relations]
for word,value in first[frame['minor_rows'][0]].items():corrupted[0][word]=corrupted[0].get(word,0)+value
corrupted[0]={w:v for w,v in corrupted[0].items() if v}
negative=certify_zero(corrupted,4,11,4,frame,a.output_workdir,label='deliberately corrupted complete source relation')
assert not negative['passed'] and negative['nonzero_residues']
result={'passed':True,'complete_positive_control':proof,'deliberate_corruption_rejected':negative,
        'comparison':'Every prescribed modular zero coordinate agrees with the previous independently modular implementation.',
        'positive_frame_is_character_complete':True,'self_cpu_seconds_including_both_controls':time.process_time()-start,
        'code_sha256':native.sha256(Path(__file__))}
output(a.output_workdir/'control.json',result);print(result,flush=True)
