"""Autonomously construct every proper-factor channel for the SU3 panel task.

No archived factor list, map, rank, cycle or dual is read. Complete channels are
enumerated from the charges. Independent tensor characters bound every finite
space. Fresh native maps give rank lower bounds; exact closed Cartan polynomials
give matching cohomology lower bounds. Both colour-conjugation parities are kept.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement, product
from math import factorial
from pathlib import Path
import argparse
import hashlib
import json
import os
import resource
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent
NATIVE=HERE.parents[0]/'su3_generator_20261124'
sys.path.insert(0,str(NATIVE))
from characters import adjoint_traces,cycle_data
from trace_algebra import contents,is_ferm
from products import factor,parity,family,weight
from flint import fmpq_mat


@cache
def weight_dimension(length,flavour,plus,minus,odd):
    if min(length,flavour,plus,minus)<0:return 0
    result=Fraction(0)
    for content in contents(length,plus,minus,flavour):
        counts=Counter(content)
        terms={():1};denominator=1
        for letter,count in counts.items():
            denominator*=factorial(count)
            next_terms=Counter()
            for previous,c in terms.items():
                for cycle,v in cycle_data(count,is_ferm(letter)):
                    next_terms[tuple(sorted(previous+cycle,reverse=True))]+=c*v
            terms=dict(next_terms)
        for cycles,c in terms.items():
            ordinary,conjugated=adjoint_traces(cycles,3)
            result+=Fraction(c*(ordinary+(-1 if odd else 1)*conjugated),2*denominator)
    assert result.denominator==1 and result>=0
    return int(result)


@cache
def dimension(length,flavour,plus,minus,odd):
    if plus<minus:return 0
    value=weight_dimension(length,flavour,plus,minus,odd)-weight_dimension(length,flavour,plus+1,minus-1,odd)
    assert value>=0
    return value


def factor_pairs():
    # Every proper multitrace partition of length seven has a factor of
    # length two or three. A dotted singlet couples equal dotted spins.
    answer=[]
    for length in (2,3):
        for flavour in range(4):
            for dots in range(9):
                for spin2 in range(dots%2,min(dots,8-dots)+1,2):
                    left=(length,flavour,(dots+spin2)//2,(dots-spin2)//2)
                    right=(7-length,3-flavour,(8-dots+spin2)//2,(8-dots-spin2)//2)
                    if all(f+p+m>=n and dimension(n,f,p,m,n%2) for n,f,p,m in (left,right)):
                        answer.append((left,right))
    return answer


@cache
def recipes(length,flavour,plus,minus):
    if minus<0:return ()
    target=(plus,minus,flavour,0,0)
    by_key=defaultdict(list)
    for degree in (2,3):
        for hp,hm,sp,sm,mask in product(range(2),range(2),range(plus+1),range(minus+1),range(2)):
            spec=(hp,hm,degree-hp-hm,0,0,sp,sm,mask)
            if spec[2]<0:continue
            charges=weight(spec)
            if all(a<=b for a,b in zip(charges,target)):
                by_key[degree,charges].append(spec)
    keys=sorted(by_key)
    def choose(left,remaining,start):
        if not left:
            if not any(remaining):yield ()
            return
        for i in range(start,len(keys)):
            degree,charges=keys[i]
            if degree>left:break
            rest=tuple(b-a for a,b in zip(charges,remaining))
            if min(rest)<0 or sum(rest)<left-degree:continue
            for tail in choose(left-degree,rest,i):yield (keys[i],)+tail
    answer=[]
    for selected in choose(length,target,0):
        choices=[combinations_with_replacement(by_key[key],count) for key,count in Counter(selected).items()]
        for groups in product(*choices):
            recipe=tuple(sorted(g for group in groups for g in group))
            if len({g for g in recipe if parity(g)})==sum(map(parity,recipe)):
                answer.append(recipe)
    return tuple(sorted(set(answer)))


def canonical(variables):
    odd=[v for v in variables if is_ferm(v[1])]
    if len(odd)!=len(set(odd)):return 0,()
    sign=(-1)**sum(a>b for i,a in enumerate(odd) for b in odd[i+1:])
    return sign,tuple(sorted(variables))


@cache
def cartan_factor(spec):
    result=Counter()
    for multi,coefficient in factor(spec).items():
        assert len(multi)==1
        word=multi[0]
        for colour in (0,1):
            sign,monomial=canonical(tuple((colour,letter) for letter in word))
            if sign:result[monomial]+=sign*coefficient
        for colours in product((0,1),repeat=len(word)):
            sign,monomial=canonical(tuple(zip(colours,word)))
            if sign:result[monomial]+=sign*(-1)**len(word)*coefficient
    return {key:value for key,value in result.items() if value}


@cache
def cartan_product(recipe):
    result={():Fraction(1)}
    for spec in recipe:
        following=Counter()
        for a,c in result.items():
            for b,v in cartan_factor(spec).items():
                sign,monomial=canonical(a+b)
                if sign:following[monomial]+=sign*c*v
        result={key:value for key,value in following.items() if value}
    return result


@cache
def graviton_weight(length,flavour,plus,minus):
    if minus<0:return 0
    rows=[cartan_product(recipe) for recipe in recipes(length,flavour,plus,minus)]
    columns=sorted({key for row in rows for key in row})
    if not rows or not columns:return 0
    lookup={key:i for i,key in enumerate(columns)}
    matrix=fmpq_mat(len(rows),len(columns))
    for i,row in enumerate(rows):
        for key,value in row.items():matrix[i,lookup[key]]=str(value)
    return matrix.rank()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sources',type=Path,required=True)
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--enumerate-only',action='store_true')
    args=parser.parse_args()
    started=time.monotonic();cpu=time.process_time_ns()
    pairs=factor_pairs();factors=sorted({key for pair in pairs for key in pair})
    required=sorted({(n,f,p,m) for y,f,p,m in factors for n in (y-1,y)
                     if all(sum(dimension(l,f,p,m,c) for c in (0,1)) for l in (n,n+1))})
    args.work.mkdir(parents=True,exist_ok=True)
    registration=dict(group='SU3',theta=[3,0,0],dotted=[4,4],length=7,
                      factor_pairs=pairs,factor_sectors=factors,native_map_sectors=required,
                      input_answer_data=False,algorithm_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (args.work/'factor-manifest.json').write_text(json.dumps(registration,indent=2)+'\n')
    print(json.dumps({'factor_pairs':len(pairs),'factor_sectors':len(factors),'native_maps':len(required)}),flush=True)
    if args.enumerate_only:return
    source=args.sources/'algorithms/dual_singlets_20261118/taylor_hooks'
    manifest=json.loads((HERE/'SU3_FACTOR_SOURCE_MANIFEST.json').read_text())
    for entry in manifest:
        assert hashlib.sha256((args.sources/entry['path']).read_bytes()).hexdigest()==entry['sha256']
    binary=args.work/'unitary-parity'
    subprocess.run(['c++','-O3','-std=c++17','-pthread','-I'+str(source/'native'),str(source/'unitary_parity.cpp'),'-o',str(binary)],check=True)
    images={};total_minor_entries=0
    for index,key in enumerate(required):
        length,flavour,plus,minus=key
        seed=1+int.from_bytes(hashlib.sha256(repr(key).encode()).digest()[:4],'big')
        argv=[str(binary),'SU3',str(flavour),'0','0',str(plus),str(minus),str(length),str(seed),'2147483647','complete-image']
        before=time.monotonic()
        run=subprocess.run(argv,env=dict(os.environ,PAR_THREADS='2'),check=True,text=True,capture_output=True)
        data=json.loads(run.stdout)
        dims=[sum(dimension(l,flavour,plus,minus,c) for c in (0,1)) for l in (length,length+1)]
        assert dims==[data['cochains'],data['target_evaluations']]
        for name in ('even','odd'):
            bound=data[name]
            assert len(bound['rows'])==len(bound['columns'])==bound['rank']
            assert bound['det']!=0
            total_minor_entries+=bound['rank']**2
        images[key]=data
        path=args.work/f'map-{index:03d}.json'
        path.write_text(json.dumps(data,sort_keys=True,indent=2)+'\n')
        (args.work/f'map-{index:03d}.log').write_text(run.stderr)
        print(json.dumps({'native_map':index+1,'total':len(required),'sector':key,'dimensions':dims,
                          'ranks':[data[s]['rank'] for s in ('even','odd')],
                          'seconds':time.monotonic()-before}),flush=True)
    results=[]
    for key in factors:
        length,flavour,plus,minus=key
        lower=graviton_weight(*key)-graviton_weight(length,flavour,plus+1,minus-1)
        upper=dimension(*key,length%2)-sum(images[(l,flavour,plus,minus)]['odd' if length%2 else 'even']['rank']
                   for l in (length-1,length) if (l,flavour,plus,minus) in images)
        assert lower==upper,(key,lower,upper)
        results.append({'sector':key,'complete_cohomology_dimension':upper,
                        'closed_native_graviton_Cartan_rank_difference':lower})
    result=dict(passed=True,answer_artifacts_read=False,complete_factor_pairs=len(pairs),
                complete_factor_sectors=len(factors),complete_native_maps=len(images),
                regenerated_rank_minor_entries=total_minor_entries,
                all_factors_exhausted_by_closed_native_products=True,factors=results,
                wall_seconds=time.monotonic()-started,parent_cpu_nanoseconds=time.process_time_ns()-cpu,
                child_user_seconds=resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime,
                child_system_seconds=resource.getrusage(resource.RUSAGE_CHILDREN).ru_stime,
                scope='Full proper-factor classification for this fixed native charge block; no instanton or physical primary claim.')
    (args.work/'proper-factor-receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='factors'}),flush=True)


if __name__=='__main__':main()
