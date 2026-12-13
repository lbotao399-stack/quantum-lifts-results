"""Recover the complete A3 tensor A4 seed coordinates; verify literal equations."""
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
    parser.add_argument('--primes',type=int,nargs='+',required=True)
    args=parser.parse_args()
    recovery=load('complete_coordinate_recovery',ROOT/'algorithms/f4_to80_20261213/reconstruct.py')
    native=load('target_native',ROOT/'algorithms/f4_seventh_extension_20261212/prepare.py')
    c=native.c
    plan=json.loads((args.work/'plan.json').read_text())
    modulus=prod(args.primes)
    factors=[modulus//p*pow(modulus//p,-1,p) for p in args.primes]
    records=[];hashes={};maximum=[0,0]

    @cache
    def act_word(root,word):
        output=Counter()
        for position,index in enumerate(word):
            for replacement,value in c.br[root][index].items():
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
        for prime in args.primes:
            path=args.work/('target-seed'+str(prime))/name
            dim,original,copies,rows=recovery.read(path);assert copies==1
            if expected is None:expected=(dim,original)
            assert expected==(dim,original)
            chosen,normal=recovery.normalize(prime,dim,rows,pivots)
            if pivots is None:pivots=chosen
            assert chosen==pivots;columns.append(normal)
            hashes[str(path.relative_to(args.work))]=sha256(path.read_bytes()).hexdigest()
        exact={}
        for mask in sorted(set().union(*columns)):
            row=[]
            for j in range(dim):
                residue=sum(factor*part.get(mask,[0]*dim)[j] for factor,part in zip(factors,columns))%modulus
                value=recovery.rational(residue,modulus)
                assert value is not None,(label,mask,j,'more primes needed')
                maximum[0]=max(maximum[0],abs(value.numerator).bit_length())
                maximum[1]=max(maximum[1],value.denominator.bit_length())
                row.append(value)
            exact[mask]=row
        for i,mask in enumerate(pivots):assert exact[mask]==[Fraction(i==j) for j in range(dim)]
        for mask in exact:
            assert mask.bit_count()==4
            word=tuple(index for index in range(52) if mask>>index&1)
            assert tuple(sum(native.weights[index][i] for index in word) for i in range(4))==tuple(x-y for x,y in zip(label,(0,0,2,0)))
        for j in range(dim):
            polynomial={tuple(index for index in range(52) if mask>>index&1):row[j]
                        for mask,row in exact.items() if row[j]}
            bracket={}
            for word,value in polynomial.items():
                for a in range(4):
                    for b in range(a+1,4):
                        remainder=word[:a]+word[a+1:b]+word[b+1:]
                        for index,coefficient in c.br[word[a]][word[b]].items():
                            key=(index,remainder)
                            bracket[key]=bracket.get(key,0)+(-1)**(a+b-1)*coefficient*value
            assert not any(bracket.values()),(label,j,'bracket')
            for simple,root in enumerate(c.data['raising']):
                output=polynomial
                for _ in range((1,1,3,1)[simple]):output=act(root,output)
                assert not output,(label,j,'raising',simple)
        records.append({'weight':label,'dimension':dim,'ambient_seed_coordinates':original,
                        'pivot_masks':list(map(str,pivots)),
                        'seed_rows':{str(mask):list(map(str,row)) for mask,row in exact.items()}})
    result={'passed':True,'primes':args.primes,'records':records,'modular_input_sha256':hashes,
            'plan_sha256':sha256((args.work/'plan.json').read_bytes()).hexdigest(),
            'maximum_numerator_denominator_bits':maximum,
            'total_seed_columns':sum(r['dimension'] for r in records),
            'scope':'Every complete A3 tensor A4 highest coordinate kernel; literal rational bracket/power equations and pivot independence verified.'}
    (args.work/'target-kernels.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'passed':True,'types':len(records),'columns':result['total_seed_columns'],'largest_bits':maximum}))

if __name__=='__main__':main()
