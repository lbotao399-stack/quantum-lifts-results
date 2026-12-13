"""Reconstruct and check both complete exterior-square/exterior-cube targets."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
import importlib.util
import json
from math import prod
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]


def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--count',type=int,required=True)
    args=parser.parse_args()
    recovery=load('scalar_map_target_recovery',ROOT/'algorithms/f4_to80_20261213/reconstruct.py')
    native=load('scalar_map_target_native',ROOT/'algorithms/f4_seventh_extension_20261212/prepare.py')
    plan=json.loads((args.work/'plan.json').read_text())
    primes=json.loads((args.work/'primes.json').read_text())[:args.count]
    modulus=prod(primes);factors=[modulus//p*pow(modulus//p,-1,p) for p in primes]
    records=[];hashes={};maximum=[0,0]

    @cache
    def act_word(root,word):
        output=Counter()
        for position,index in enumerate(word):
            for replacement,value in native.c.br[root][index].items():
                changed=word[:position]+(replacement,)+word[position+1:]
                if len(set(changed))!=len(changed):continue
                sign=(-1)**sum(changed[i]>changed[j] for i in range(len(changed)) for j in range(i+1,len(changed)))
                output[tuple(sorted(changed))]+=sign*value
        return tuple((word,value) for word,value in output.items() if value)

    def act(root,poly):
        output={}
        for word,value in poly.items():
            for target,coefficient in act_word(root,word):output[target]=output.get(target,0)+value*coefficient
        return {word:value for word,value in output.items() if value}

    for label in plan['target_weights']:
        name='_'.join(map(str,label))+'.txt';columns=[];pivots=None;expected=None
        for prime in primes:
            path=args.work/('target-seed'+str(prime))/name
            lines=path.read_text().splitlines()
            dim,original,copies=map(int,lines[0].split());assert copies==1
            rows={}
            for line in lines[1:]:
                key,*values=map(int,line.split())
                assert key not in rows and (key&((1<<52)-1)).bit_count()==3 and len(values)==dim
                rows[key]=values
            if expected is None:expected=(dim,original)
            assert expected==(dim,original)
            chosen,normal=recovery.normalize(prime,dim,rows,pivots)
            if pivots is None:pivots=chosen
            assert chosen==pivots;columns.append(normal)
            hashes[str(path.relative_to(args.work))]=sha256(path.read_bytes()).hexdigest()
        exact={}
        for key in sorted(set().union(*columns)):
            row=[]
            for j in range(dim):
                residue=sum(factor*part.get(key,[0]*dim)[j] for factor,part in zip(factors,columns))%modulus
                value=recovery.rational(residue,modulus)
                assert value is not None,(label,key,j,'more primes needed')
                maximum[0]=max(maximum[0],abs(value.numerator).bit_length())
                maximum[1]=max(maximum[1],value.denominator.bit_length())
                row.append(value)
            exact[key]=row
        for i,key in enumerate(pivots):assert exact[key]==[Fraction(i==j) for j in range(dim)]
        for key in exact:
            branch=key>>52;mask=key&((1<<52)-1)
            assert 0<=branch<2 and mask.bit_count()==3
            word=tuple(i for i in range(52) if mask>>i&1)
            assert tuple(sum(native.weights[i][k] for i in word) for k in range(4))==tuple(x-y for x,y in zip(label,plan['square_types'][branch]))
        for column in range(dim):
            for branch,first in enumerate(plan['square_types']):
                polynomial={tuple(i for i in range(52) if key>>i&1):row[column]
                            for key,row in exact.items() if key>>52==branch and row[column]}
                for simple,root in enumerate(native.c.data['raising']):
                    output=polynomial
                    for _ in range(first[simple]+1):output=act(root,output)
                    assert not output,(label,column,branch,simple)
        records.append({'weight':label,'dimension':dim,'ambient_seed_coordinates':original,
                        'pivot_masks':list(map(str,pivots)),
                        'seed_rows':{str(key):list(map(str,row)) for key,row in exact.items()}})
    result={'passed':True,'primes':primes,'records':records,'modular_input_sha256':hashes,
            'plan_sha256':sha256((args.work/'plan.json').read_bytes()).hexdigest(),
            'maximum_numerator_denominator_bits':maximum,
            'total_seed_columns':sum(r['dimension'] for r in records),
            'square_types':plan['square_types'],
            'scope':'Both entire exterior-square branches against the full exterior cube; every simple-power equation and pivot minor verified.'}
    (args.work/'target-kernels.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'passed':True,'types':len(records),'columns':result['total_seed_columns'],'largest_bits':maximum}))


if __name__=='__main__':main()
