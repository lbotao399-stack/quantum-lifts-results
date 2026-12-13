"""Complete exterior-cube coordinates for literal scalar-transfer equations.

Every irreducible summand and every native exterior word is retained. All
changes of coordinates are square and invertible. No state projector is
constructed, applied, or used to choose a complement.
"""
import argparse
from collections import defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
import importlib.util
from itertools import combinations
import json
from math import gcd, lcm
import os
from pathlib import Path
import resource
import signal
from time import monotonic_ns, process_time_ns

from flint import fmpq_mat, nmod_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PRIME = 1000003
SQUARE_TYPES = ((1,0,0,0), (0,1,0,0))
CUBE_TYPES = ((0,0,0,0), (0,0,0,2), (0,1,0,0), (2,0,0,0), (0,0,2,0))


def load(path):
    specification = importlib.util.spec_from_file_location('scalar_native_colour', path)
    result = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(result)
    return result


def add(row, key, value):
    result = row.get(key, 0) + value
    if result:
        row[key] = result
    else:
        row.pop(key, None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    os.sched_setaffinity(0, {1})
    resource.setrlimit(resource.RLIMIT_AS, (4294967296, 4294967296))
    resource.setrlimit(resource.RLIMIT_CPU, (900, 902))
    signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(TimeoutError('registered elapsed cap')))
    signal.alarm(900)
    started, cpu = monotonic_ns(), process_time_ns()
    native_path = ROOT / 'algorithms/f4_seventh_extension_20261212/prepare.py'
    native = load(native_path)
    native.audit()
    colour = native.c
    raising, lowering = colour.data['raising'], colour.data['lowering']
    weights = native.weights

    @cache
    def word_weight(mask):
        return tuple(sum(weights[a][i] for a in native.items(mask)) for i in range(4))

    def act(vector, root):
        result = {}
        for mask, coefficient in vector.items():
            word = list(native.items(mask))
            for position, a in enumerate(word):
                for b, value in colour.br[root][a].items():
                    changed = word.copy()
                    changed[position] = b
                    output, sign = native.wedge(changed)
                    if sign:
                        add(result, output, coefficient * value * sign)
        return result

    spaces = {}
    for degree in (2,3):
        grouped = defaultdict(list)
        for word in combinations(range(52), degree):
            mask, sign = native.wedge(word)
            assert sign == 1
            grouped[word_weight(mask)].append(mask)
        spaces[degree] = {weight: sorted(words) for weight, words in grouped.items()}
    assert sum(map(len, spaces[3].values())) == 22100

    def lowest(degree, label):
        monomials = spaces[degree][tuple(-x for x in label)]
        rows = defaultdict(dict)
        for column, mask in enumerate(monomials):
            for root in lowering:
                for output, value in act({mask:1}, root).items():
                    rows[root,output][column] = value
        matrix = [[row.get(column, 0) for column in range(len(monomials))]
                  for _,row in sorted(rows.items())]
        reduced, rank = fmpq_mat(matrix).rref()
        pivots = [next(j for j in range(len(monomials)) if reduced[i,j]) for i in range(rank)]
        free = [j for j in range(len(monomials)) if j not in pivots]
        assert len(free) == 1
        vector = [Fraction(0) for _ in monomials]
        vector[free[0]] = Fraction(1)
        for i,pivot in reversed(list(enumerate(pivots))):
            vector[pivot] = -sum(Fraction(str(reduced[i,j])) * vector[j]
                                 for j in range(pivot+1,len(monomials)))
        denominator = lcm(*(x.denominator for x in vector))
        integers = [int(x * denominator) for x in vector]
        divisor = gcd(*integers)
        integers = [x // divisor for x in integers]
        result = {mask:value for mask,value in zip(monomials,integers) if value}
        assert all(not act(result, root) for root in lowering)
        return result

    low2 = [lowest(2, label) for label in SQUARE_TYPES]
    low3 = [lowest(3, label) for label in CUBE_TYPES]
    nodes, complete = [], defaultdict(list)
    dimensions = []
    for branch, initial in enumerate(low3):
        pending = {tuple(-x for x in CUBE_TYPES[branch]): [(initial,-1,-1)]}
        count = 0
        while pending:
            following = defaultdict(list)
            for weight, candidates in sorted(pending.items()):
                monomials = spaces[3][weight]
                matrix = nmod_mat([[vector.get(mask,0) % PRIME for vector,_,_ in candidates]
                                   for mask in monomials], PRIME)
                reduced, rank = matrix.rref()
                pivots = [next(j for j in range(len(candidates)) if reduced[i,j]) for i in range(rank)]
                for pivot in pivots:
                    vector, parent, root = candidates[pivot]
                    identifier = len(nodes)
                    node = {'branch':branch,'weight':weight,'parent':parent,'root':root,
                            'vector':vector}
                    nodes.append(node)
                    complete[weight].append(identifier)
                    count += 1
                    for simple in raising:
                        image = act(vector,simple)
                        if image:
                            target = tuple(a+b for a,b in zip(weight,weights[simple]))
                            assert all(word_weight(mask) == target for mask in image)
                            following[target].append((image,identifier,simple))
            pending = following
        dimensions.append(count)
        print(json.dumps({'branch':CUBE_TYPES[branch],'complete_columns':count,'total':len(nodes)}), flush=True)
    assert len(nodes) == 22100

    # Verify every entire weight block as an invertible coordinate change.
    for weight, monomials in spaces[3].items():
        selected = complete[weight]
        assert len(selected) == len(monomials)
        matrix = nmod_mat([[nodes[j]['vector'].get(mask,0) % PRIME for j in selected]
                          for mask in monomials], PRIME)
        assert matrix.rank() == len(monomials)

    # All 52 wedge inputs for both complete exterior-square summands.
    requests = defaultdict(list)
    for branch, lowest_vector in enumerate(low2):
        for a in range(52):
            vector = {}
            for mask,value in lowest_vector.items():
                output, sign = native.wedge((a,) + native.items(mask))
                if sign:
                    add(vector,output,value*sign)
            weight = tuple(weights[a][i]-SQUARE_TYPES[branch][i] for i in range(4))
            requests[weight].append((branch,a,vector))
    coordinates = []
    for weight, group in sorted(requests.items()):
        monomials = spaces[3].get(weight,[])
        selected = complete.get(weight,[])
        if not monomials:
            assert all(not vector for _,_,vector in group)
            for branch,a,_ in group:
                coordinates.append({'square_branch':branch,'colour':a,'terms':[]})
            continue
        matrix = fmpq_mat([[nodes[j]['vector'].get(mask,0) for j in selected]
                           for mask in monomials])
        values = fmpq_mat([[vector.get(mask,0) for _,_,vector in group] for mask in monomials])
        solved = matrix.solve(values)
        assert matrix * solved == values
        for column,(branch,a,_) in enumerate(group):
            coordinates.append({'square_branch':branch,'colour':a,
                                'terms':[[j,str(solved[i,column])] for i,j in enumerate(selected) if solved[i,column]]})
    assert len(coordinates) == 104
    signal.alarm(0)
    result = {'prime_for_independence':PRIME,'cube_types':CUBE_TYPES,'square_types':SQUARE_TYPES,
              'cube_dimensions':dimensions,'total_native_words':22100,
              'lowest_square_vectors':low2,'lowest_cube_vectors':low3,'nodes':nodes,
              'wedge_coordinates':sorted(coordinates,key=lambda x:(x['square_branch'],x['colour'])),
              'complete_weight_blocks':len(complete),
              'maximum_weight_block':max(map(len,complete.values())),
              'native_input_sha256':{str(native_path.relative_to(ROOT)):sha256(native_path.read_bytes()).hexdigest(),
                                     str(native_path.with_name('native.b64').relative_to(ROOT)):sha256(native_path.with_name('native.b64').read_bytes()).hexdigest()},
              'processor_nanoseconds':process_time_ns()-cpu,'elapsed_nanoseconds':monotonic_ns()-started,
              'peak_resident_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
              'projection_constructed':False,'score_claim':0}
    target = args.output/'cube-frame.json'
    target.write_text(json.dumps(result,sort_keys=True,separators=(',',':'))+'\n')
    print(json.dumps({'complete':True,'cube_dimensions':dimensions,'weight_blocks':len(complete),
                      'maximum_weight_block':result['maximum_weight_block'],
                      'rational_wedge_vectors':104,'sha256':sha256(target.read_bytes()).hexdigest(),
                      'processor_nanoseconds':result['processor_nanoseconds']}),flush=True)


if __name__ == '__main__':
    main()
