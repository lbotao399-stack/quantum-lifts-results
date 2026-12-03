"""Regenerate ALL proper-factor native matrices; no archived matrix is read."""
import argparse
from functools import cache
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import time


def run(definitions, output):
    definitions=Path(definitions).resolve()
    generic=definitions/'algorithms/dual_singlets_20261118'
    sys.path.insert(0,str(generic))
    from mixed33_exact import exact
    from sp3_omega_products import all_products
    from su3_bmn_parity_products import labelled
    from trace_descent import dimensions

    @cache
    def dimension(length,flavour,plus,minus,odd):
        return sum(dimensions((plus,minus,flavour,0,0),length,3,'SU-' if odd else 'SU+').values())

    @cache
    def graviton_weight(length,flavour,plus,minus):
        if minus<0: return 0
        recipes=all_products(3,(plus,minus,flavour,0,0),length,include_odd_powers=True)
        columns=[labelled(recipe,True) for family in recipes.values() for recipe in family]
        return len(exact(columns)[0])

    pairs=[]
    for length in (2,3):
        for flavour in range(4):
            for dots in range(9):
                for spin2 in range(dots%2,min(dots,8-dots)+1,2):
                    left=(length,flavour,(dots+spin2)//2,(dots-spin2)//2)
                    right=(7-length,3-flavour,(8-dots+spin2)//2,(8-dots-spin2)//2)
                    if all(f+p+m>=n and dimension(n,f,p,m,n%2) for n,f,p,m in (left,right)):
                        pairs.append((left,right))
    factors=sorted({key for pair in pairs for key in pair})
    required=sorted({(n,f,p,m) for y,f,p,m in factors for n in (y-1,y)
                     if all(any(dimension(l,f,p,m,parity) for parity in (0,1)) for l in (n,n+1))})
    output=Path(output)
    output.parent.mkdir(parents=True,exist_ok=True)
    binary=output.parent/'unitary_parity'
    source=generic/'taylor_hooks'
    subprocess.run(['c++','-O3','-std=c++17','-pthread','-I'+str(source/'native'),
                    str(source/'unitary_parity.cpp'),'-o',str(binary)],check=True)
    matrices={}
    started=time.monotonic()
    for position,key in enumerate(required):
        length,flavour,plus,minus=key
        seed=2026120400+1009*position
        args=[flavour,0,0,plus,minus,length,seed,2147483647,'complete-image']
        raw=subprocess.check_output([str(binary),'SU3',*map(str,args)],env=dict(os.environ,PAR_THREADS='1'))
        data=json.loads(raw)
        assert data['mode']=='complete_colour_image' and data['gauge']=='SU3'
        assert data['sector']==[flavour,0,0,plus,minus] and data['length']==length
        sizes=[sum(dimension(l,flavour,plus,minus,c) for c in (0,1)) for l in (length,length+1)]
        assert sizes==[data['cochains'],data['target_evaluations']]
        for sign in ('even','odd'):
            minor=data[sign]
            assert 0<minor['det']<data['prime']
            for field,bound in zip(('columns','rows'),sizes):
                assert len(minor[field])==len(set(minor[field]))==minor['rank']
                assert all(0<=i<bound for i in minor[field])
        matrices[key]=data
        print(json.dumps(dict(stage='fresh_proper_factor',done=position+1,total=len(required),
                              key=key,seconds=time.monotonic()-started)),flush=True)
    bounds={}
    for key in factors:
        length,flavour,plus,minus=key
        sign='odd' if length%2 else 'even'
        adjacent=[(l,flavour,plus,minus) for l in (length-1,length)]
        upper=dimension(*key,length%2)-sum(matrices[k][sign]['rank'] for k in adjacent if k in matrices)
        lower=graviton_weight(*key)-graviton_weight(length,flavour,plus+1,minus-1)
        assert lower==upper,(key,lower,upper)
        bounds[key]=(lower,upper)
    result=dict(schema='fresh-complete-proper-factors-v1',matrices=list(matrices.items()),
                bounds=list(bounds.items()),pairs=pairs,
                summary=dict(classical_matrices=len(matrices),factor_sectors=len(factors),factor_pairs=len(pairs),
                    pairs_with_both_factors_nonzero=sum(all(bounds[key][0] for key in pair) for pair in pairs)),
                coverage='Every positive-length split is 2+5 or3+4, after grouping factors; native length1 traces vanish. A dotted singlet couples equal spins. Flavour(theta1=3,theta2=theta3=0) forces highest symmetric flavour factors. All allowed derivatives are included.',
                archived_results_read=False)
    output.write_bytes(gzip.compress((json.dumps(result,sort_keys=True,separators=(',',':'))+'\n').encode(),compresslevel=1,mtime=0))
    print(json.dumps(result['summary']),flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('definitions',type=Path);parser.add_argument('output',type=Path)
    args=parser.parse_args();run(args.definitions,args.output)
