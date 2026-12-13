"""Independent bit-sign replay of every integer frame and wedge equation."""
import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
from time import process_time_ns

from flint import nmod_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--frame',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    started=process_time_ns()
    source=ROOT/'algorithms/f4_seventh_extension_20261212/prepare.py'
    spec=importlib.util.spec_from_file_location('frame_review_native',source)
    native=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(native)
    data=json.loads(args.frame.read_text())
    nodes=data['nodes']
    for node in nodes:
        node['vector']={int(key):int(value) for key,value in node['vector'].items()}
    brackets=native.c.br
    def add(row,key,value):
        value+=row.get(key,0)
        if value:
            row[key]=value
        else:
            row.pop(key,None)
    def act(vector,root):
        result={}
        for mask,value in vector.items():
            left=mask
            while left:
                bit=left&-left
                left-=bit
                colour=bit.bit_length()-1
                rest=mask^bit
                first=(mask&(bit-1)).bit_count()
                for replacement,coefficient in brackets[root][colour].items():
                    new=1<<replacement
                    if rest&new:
                        continue
                    sign=(-1)**(first+(rest&(new-1)).bit_count())
                    add(result,rest|new,value*coefficient*sign)
        return result
    complete=defaultdict(list)
    coefficients=0
    for identifier,node in enumerate(nodes):
        vector=node['vector']
        weight=tuple(node['weight'])
        for mask,value in vector.items():
            assert mask.bit_count()==3 and mask>>52==0 and value
            colours=[i for i in range(52) if mask>>i&1]
            assert tuple(sum(native.weights[i][a] for i in colours) for a in range(4))==weight
        if node['parent']<0:
            assert node['root']==-1
            assert vector=={int(k):int(v) for k,v in data['lowest_cube_vectors'][node['branch']].items()}
            assert all(not act(vector,f) for f in native.c.data['lowering'])
        else:
            assert 0<=node['parent']<identifier and node['root'] in native.c.data['raising']
            assert nodes[node['parent']]['branch']==node['branch']
            assert act(nodes[node['parent']]['vector'],node['root'])==vector
        complete[weight].append(identifier)
        coefficients+=len(vector)
    words=defaultdict(list)
    for i in range(52):
        for j in range(i+1,52):
            for k in range(j+1,52):
                weight=tuple(native.weights[i][a]+native.weights[j][a]+native.weights[k][a] for a in range(4))
                words[weight].append((1<<i)|(1<<j)|(1<<k))
    assert set(words)==set(complete) and len(nodes)==22100
    for weight,monomials in words.items():
        selected=complete[weight]
        assert len(monomials)==len(selected)
        matrix=nmod_mat([[nodes[j]['vector'].get(mask,0)%1000033 for j in selected]
                         for mask in monomials],1000033)
        assert matrix.rank()==len(selected)
    checked=0
    for row in data['wedge_coordinates']:
        low={int(k):int(v) for k,v in data['lowest_square_vectors'][row['square_branch']].items()}
        bit=1<<row['colour']
        literal={}
        for mask,value in low.items():
            if not mask&bit:
                add(literal,mask|bit,value*(-1)**((mask&(bit-1)).bit_count()))
        recovered={}
        for identifier,coefficient in row['terms']:
            coefficient=Fraction(coefficient)
            for mask,value in nodes[identifier]['vector'].items():
                add(recovered,mask,coefficient*value)
        assert recovered==literal
        checked+=1
    assert checked==104
    receipt={'passed':True,'native_cube_columns':22100,'weight_blocks':len(words),
             'native_integer_coefficients':coefficients,'independent_pivot_prime':1000033,
             'exact_wedge_vector_equations':checked,'frame_sha256':sha256(args.frame.read_bytes()).hexdigest(),
             'reviewer_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
             'processor_nanoseconds':process_time_ns()-started,
             'scope':'Complete integer exterior-cube coordinates, literal raising words, all rational native wedge evaluations; no projection.'}
    args.output.write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt),flush=True)


if __name__=='__main__':
    main()
