#!/usr/bin/env python3
"""Independent seven-letter BMN inventory and literal-rim-strip Sp characters."""
from collections import Counter
import hashlib
from itertools import permutations
import json
from pathlib import Path
import resource
import sys
import time

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'algorithms/symplectic_independent_20261204'))
import characters

def inventory(weight,length):
    u,v,w=weight
    if min(weight)<0 or sum(weight)<length:
        return
    for triple in range((u+v+w-length)//2+1):
        pairs=u+v+w-length-2*triple
        for ab in range(pairs+1):
            for ac in range(pairs-ab+1):
                bc=pairs-ab-ac
                singles=(u-triple-ab-ac,v-triple-ab-bc,w-triple-ac-bc)
                if min(singles)<0:
                    continue
                bosons=tuple(sorted((x for x in (*singles,triple) if x),reverse=True))
                fermions=tuple(sorted((x for x in (ab,ac,bc) if x),reverse=True))
                assert sum(bosons)+sum(fermions)==length
                yield bosons,fermions

def dimension(length):
    value=Counter()
    calls=Counter()
    for perm in permutations(range(3)):
        weight=tuple((8,3,3)[i]+perm[i]-i for i in range(3))
        sign=(-1)**sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])
        for bosons,fermions in inventory(weight,length):
            value[sum(fermions)]+=sign*characters.gauge_multiplicity(bosons,fermions,4)
            calls[sum(fermions)]+=1
    assert all(v>=0 for v in value.values())
    return {d:v for d,v in sorted(value.items()) if v},dict(calls)

if __name__=='__main__':
    resource.setrlimit(resource.RLIMIT_CPU,(600,610))
    started,cpu=time.monotonic_ns(),time.process_time_ns()
    expected={10:{0:110,2:2244,4:2669},11:{1:2176,3:7213},12:{0:739,2:8416}}
    records=[]
    for length in (10,11,12):
        values,calls=dimension(length)
        assert values==expected[length]
        records.append(dict(length=length,fermion_dimensions=values,total=sum(values.values()),weyl_inventory_terms=calls))
        print(json.dumps(records[-1]),flush=True)
    result=dict(passed=True,method='Independent seven-letter occupation inventory, GL3 Weyl alternation and literal rim-strip Sp characters',
        records=records,source_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__).resolve(),Path(characters.__file__))},
        wall_ns=time.monotonic_ns()-started,cpu_ns=time.process_time_ns()-cpu,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    Path(sys.argv[1]).write_text(json.dumps(result,indent=2)+'\n')
