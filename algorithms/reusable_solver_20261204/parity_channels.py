"""Close all colour-conjugation alternatives of the proper-product census.

There are65 raw nonzero charge pairs and130 parity assignments. The56 pairs in
the factor classification are the potentially surviving native-parity channels.
Every other assignment has a factor whose cohomology upper bound is exactly0.
The upper bound remains valid when an unneeded adjacent rank is replaced by0.
"""
import argparse
import hashlib
import json
from pathlib import Path
import time
from proper_factors import dimension


def verify(work):
    started=time.monotonic_ns()
    manifest=json.loads((work/'factor-manifest.json').read_text())
    images={tuple(key):json.loads((work/f'map-{index:03d}.json').read_text())
            for index,key in enumerate(manifest['native_map_sectors'])}
    factors={tuple(row['sector']):row for row in json.loads((work/'proper-factor-receipt.json').read_text())['factors']}
    def bound(sector,odd):
        n,f,p,m=sector
        return dimension(*sector,odd)-sum(images[(l,f,p,m)]['odd' if odd else 'even']['rank']
                       for l in (n-1,n) if (l,f,p,m) in images)
    channels=[]
    for n in (2,3):
        for f in range(4):
            for dots in range(9):
                for spin in range(dots%2,min(dots,8-dots)+1,2):
                    left=(n,f,(dots+spin)//2,(dots-spin)//2)
                    right=(7-n,3-f,(8-dots+spin)//2,(8-dots-spin)//2)
                    if not all(sum(dimension(*s,c) for c in (0,1)) for s in (left,right)):continue
                    for odd in (0,1):
                        upper=[bound(left,odd),bound(right,1-odd)]
                        assert min(upper)>=0
                        if all(upper):
                            assert odd==n%2 and left in factors and right in factors
                            assert upper==[factors[s]['complete_cohomology_dimension'] for s in (left,right)]
                        channels.append(dict(left=left,right=right,left_odd=odd,right_odd=1-odd,
                                             cohomology_upper_bounds=upper,
                                             status='zero product' if 0 in upper else 'complete closed-generator product span'))
    result=dict(passed=True,raw_charge_pairs=len(channels)//2,complete_parity_channels=len(channels),
                zero_product_channels=sum(r['status']=='zero product' for r in channels),
                surviving_product_channels=sum(r['status']!='zero product' for r in channels),
                channels=channels,wall_nanoseconds=time.monotonic_ns()-started,
                code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                factor_manifest_sha256=hashlib.sha256((work/'factor-manifest.json').read_bytes()).hexdigest(),
                proof='Exact character dimensions minus freshly generated incoming/outgoing rank lower bounds; a zero bound excludes the entire factor cohomology. Every potentially nonzero product is covered by the complete112-sector factor classification.')
    (work/'complete-parity-channels.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work',type=Path)
    result=verify(parser.parse_args().work)
    print(json.dumps({k:v for k,v in result.items() if k!='channels'}))
