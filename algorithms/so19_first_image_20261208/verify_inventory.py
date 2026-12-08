"""Independent exact review of the complete SO(19) first-image inventory.

Uses only Python's standard library and immutable local git objects. No native
character implementation is imported. The archived finite-rank adjoint
characters and the stated stable trace-generator presentation are shared
mathematical inputs; neither native relation recipes nor differential ranks
are constructed here.
"""

from functools import lru_cache
from fractions import Fraction
from math import factorial,comb
from collections import Counter
from pathlib import Path
import argparse,json,hashlib,subprocess,time

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--out',type=Path,required=True)
args=parser.parse_args()
START=time.process_time()

@lru_cache(None)
def parts(n,maximum=None):
    if n==0:return ((),)
    if maximum is None or maximum>n:maximum=n
    return tuple((first,)+tail for first in range(maximum,0,-1) for tail in parts(n-first,first))

def conjugate(shape):return tuple(sum(x>=j for x in shape) for j in range(1,max(shape,default=0)+1))

@lru_cache(None)
def subdiagrams(shape,total):
    result=[]
    def visit(i,remaining,previous,row):
        if i==len(shape):
            if remaining==0:result.append(tuple(x for x in row if x))
            return
        for k in range(min(previous,shape[i],remaining),-1,-1):
            capacity=sum(min(k,x) for x in shape[i+1:])
            if remaining-k<=capacity:visit(i+1,remaining-k,k,row+(k,))
    visit(0,total,total,())
    return tuple(result)

@lru_cache(None)
def strips(shape,degree):
    result=[]
    for smaller in subdiagrams(shape,sum(shape)-degree):
        cells={(row,col) for row,size in enumerate(shape) for col in range(smaller[row] if row<len(smaller) else 0,size)}
        if not cells or len(cells)!=degree:continue
        if any({(row+1,col),(row,col+1),(row+1,col+1)}<=cells for row,col in cells):continue
        reached={next(iter(cells))};pending=list(reached)
        while pending:
            row,col=pending.pop()
            for adjacent in ((row-1,col),(row+1,col),(row,col-1),(row,col+1)):
                if adjacent in cells and adjacent not in reached:
                    reached.add(adjacent);pending.append(adjacent)
        if reached!=cells:continue
        result.append((smaller,(-1)**(len({row for row,col in cells})-1)))
    return tuple(result)

@lru_cache(None)
def symmetric_character(shape,cycles):
    assert sum(shape)==sum(cycles)
    if not cycles:return int(not shape)
    if max(cycles)==1:
        dual=conjugate(shape);hooks=1
        for i,length in enumerate(shape):
            for j in range(length):hooks*=length-j+dual[j]-i-1
        return factorial(sum(shape))//hooks
    return sum(sign*symmetric_character(smaller,cycles[1:]) for smaller,sign in strips(shape,cycles[0]))

def z(cycles):
    value=1
    for length,count in Counter(cycles).items():value*=length**count*factorial(count)
    return value

# Separate integer recurrence: even generators update in increasing total degree;
# odd generators update in decreasing total degree, so occupancy is at most one.
def full_ordered_dimension(weight):
    from itertools import product
    grid=list(product(*(range(x+1) for x in weight)))
    grid.sort(key=lambda x:(sum(x),x))
    position={w:i for i,w in enumerate(grid)}
    values=[0]*len(grid);values[position[(0,0,0,0,0)]]=1
    generators=[]
    for a in (0,1):
      for b in (0,1):
       for c,d,e in product(*(range(x+1) for x in weight[2:])):
        g=(a,b,c,d,e)
        if sum(g)>0 and sum(g)%2==0:generators.append(g)
    for g in generators:
        iterable=grid if (g[0]+g[1])%2==0 else reversed(grid)
        for target in iterable:
            if all(x>=y for x,y in zip(target,g)):
                predecessor=tuple(x-y for x,y in zip(target,g))
                values[position[target]]+=values[position[predecessor]]
    return values[position[weight]],len(generators)

size_results=[]
for weight in [(4,4,2,2,2),(6,6,4,4,4)]:
    dimension,generators=full_ordered_dimension(weight)
    production=json.loads((HERE/'character-pilot-receipt.json').read_text())
    original=next(row for row in production['calculations'] if row.get('weight_dotted_first')==list(weight))
    assert dimension==original['dimension']
    assert generators==original['complete_trace_generator_count']
    size_results.append({'weight':list(weight),'dimension':dimension,'generator_count':generators})
    print('size',size_results[-1],flush=True)

packet=json.loads((HERE/'complete-taylor-inventory.json').read_text())
outer_shapes=[tuple(row['ordinary_gauge_partition']) for row in packet['inventory']]
assert len(outer_shapes)==len(set(outer_shapes))==10
assert all(row['multiplicity']==1 for row in packet['inventory'])
assert all(conjugate(tuple(row['ordinary_gauge_partition']))==tuple(row['Taylor_diagram']) for row in packet['inventory'])

def induced(cycles):
    types=tuple(Counter(cycles).items());total=0
    def visit(i,first,second,first_degree,coefficient):
        nonlocal total
        if i==len(types):
            if first_degree==12:
                total+=coefficient*symmetric_character((2,)*6,tuple(sorted(first,reverse=True)))*symmetric_character((4,)*3,tuple(sorted(second,reverse=True)))
            return
        length,count=types[i]
        for taken in range(min(count,(12-first_degree)//length)+1):
            visit(i+1,first+(length,)*taken,second+(length,)*(count-taken),first_degree+taken*length,coefficient*comb(count,taken))
    visit(0,(),(),0,1)
    return total

checked=0
for cycles in parts(24):
    lhs=induced(cycles)
    rhs=sum(symmetric_character(shape,cycles) for shape in outer_shapes)
    assert lhs==rhs,(cycles,lhs,rhs)
    checked+=1
print('LR character identity on',checked,'classes',time.process_time()-START,flush=True)

relation_results=[]
for length in (24,23):
    tab=next(x for x in packet['completed_lengths'] if x['length']==length)
    rows=tab['exact_character_table']
    canonical=json.dumps(rows,separators=(',',':')).encode()
    assert hashlib.sha256(canonical).hexdigest()==tab['exact_character_table_sha256']
    traces={tuple(sorted(cycles,reverse=True)):value for cycles,value in rows}
    assert set(traces)==set(parts(length))
    dimensions=[]
    for inventory in packet['inventory']:
        shape=tuple(inventory['Taylor_diagram']);answer=Fraction()
        for cycles,trace in traces.items():
            if not trace:continue
            if length==24:
                coefficient=Fraction(symmetric_character(shape,cycles))
            else:
                ones=cycles.count(1)
                if not ones:continue
                remainder=list(cycles);remainder.remove(1)
                split=tuple(sorted(remainder+[1,1],reverse=True));joined=tuple(sorted(remainder+[2],reverse=True))
                coefficient=Fraction(ones,2)*(symmetric_character(shape,split)+symmetric_character(shape,joined))
            answer+=Fraction((-1)**(length-len(cycles))*trace,z(cycles))*coefficient
        assert answer.denominator==1 and answer>=0
        value=int(answer)
        assert value==inventory['finite_relation_dimensions'][str(length)]
        dimensions.append({'Taylor_diagram':list(shape),'dimension':value})
    relation_results.append({'length':length,'cycle_types_checked':len(traces),'total_relations':sum(x['dimension'] for x in dimensions),'dimensions':dimensions,'shared_missing_adjoint_character_sha256':tab['exact_character_table_sha256']})
    print('relation total',length,relation_results[-1]['total_relations'],time.process_time()-START,flush=True)

source_manifest=json.loads((HERE/'SOURCE_MANIFEST.json').read_text());pins=[]
for item in source_manifest['files']:
    local=(HERE/item['local_path']).read_bytes();pinned=subprocess.check_output(['git','-C',str(ROOT),'show',item['source_commit']+':'+item['source_path']])
    assert local==pinned and hashlib.sha256(local).hexdigest()==item['sha256'] and len(local)==item['bytes']
    pins.append({**item,'exact_git_blob_match':True})

# Authenticate the preregistration and the production run inventory separately
# from the numerical assertions above.
registration_commit='9e34a8844efccbfb967e6f2f689fef9368caf2ad'
registration_path='algorithms/so19_first_image_20261208/REGISTER.json'
sealed=subprocess.check_output(['git','-C',str(ROOT),'show',registration_commit+':'+registration_path])
assert sealed==(HERE/'REGISTER.json').read_bytes()
run_manifest=json.loads((HERE/'RUN_MANIFEST.json').read_text())
for record in run_manifest['records']:
    data=(HERE/record['path']).read_bytes()
    assert len(data)==record['bytes']
    assert hashlib.sha256(data).hexdigest()==record['sha256']
assert all(row['exit_status']==0 for row in run_manifest['commands'])
assert relation_results[0]['total_relations']==json.loads((HERE/'full-singlet-relation-receipt.json').read_text())['dimension']

# This only checks substitution into an inherited selected-coordinate formula.
# It is neither a native Q1 replay nor a finite-colour quotient certificate.
selected_coordinate_factor=Fraction(3*2**(10-5-4),factorial(10-5-3))
selected_coordinate_factor*=Fraction(factorial(5)*factorial(7),6*factorial(2)*8**2)
selected_coordinate_factor*=2*19-3*10-3*5-1
assert selected_coordinate_factor==-18900

# Retain the source bytes actually read for the human proof review. The review
# uses the pinned formal kernel as an input, not a fresh microscopic proof.
proof_sources=[]
for path in [
 'nonperturbative-lift/sources/all-loop/main.tex',
 'algorithms/f4_complete_source_20261124/character_inventory.py',
 'algorithms/structural_uniform_20261204/UNIFORM_PROOF.md',
]:
    raw=subprocess.check_output(['git','-C',str(ROOT),'show','f211a54107d2d44128538bf445f293837640762a:'+path])
    proof_sources.append({'source_commit':'f211a54107d2d44128538bf445f293837640762a','source_path':path,'sha256':hashlib.sha256(raw).hexdigest(),'bytes':len(raw)})

result={
 'schema':'so19-independent-inventory-review-v1',
 'passed':True,'independent_ordered_series_results':size_results,
 'complete_LR_character_identity':{'conjugacy_classes':checked,'all_characters_equal':True,'number_of_distinct_summands':10,'all_multiplicities':1,'independent_character_algorithm':'Literal partition-containment enumeration of every connected border strip with no 2-by-2 square, followed by Murnaghan-Nakayama recursion; hook-length formula for identity cycles. No pinned character function is imported.'},
 'complete_relation_counts':relation_results,
 'source_pins':pins,
 'independently_checked':'Trace-generator coefficient recurrence, complete ten-term LR character identity, literal independent symmetric-group characters, every scalar-product summand at lengths23/24, exact jet-excess-one cycle substitution, complete cycle coverage, complete archived table hashes and immutable source files.',
 'shared_inputs_not_independently_regenerated':'The stable ordered trace-generator presentation is the inherited mathematical input, while its coefficient recurrence is independently evaluated. The missing-adjoint relation characters on 1575/1255 cycle types are the archived production tables generated by the pinned orthogonal finite-invariant character primitive. The physical identification of that character as the finite-specialization kernel uses its public second-fundamental-theorem derivation. This review does not construct native finite-colour relations or evaluate Q0/Q1.',
 'sealed_registration':{'commit':registration_commit,'exact_git_blob_match':True},
 'production_run_manifest_hashes_all_match':True,
 'selected_coordinate_sanity':{'exact_value':str(selected_coordinate_factor),'scope':'Substitution into the inherited formula only; no native first-image replay or quotient decision.'},
 'source_support_proof_review':{
  'charge_only_cutoffs':{'SO19_S10':10,'SO25_S13':13,'SO26_S14':14},
  'conditional_Taylor_Ward_cutoffs':{'SO19_S10':7,'SO25_S13':10,'SO26_S14':11},
  'conditional_exclusions_require':'The full all-order Taylor Ward selected-highest-weight rule; no new proof is supplied in this package.',
  'bare_higher_operation_support':'Every homogeneous coefficient has Taylor degree minus length equal to one. The pinned bare Q_k consumes k+1 letters, hence at most k+2 scalar slots, while its flavour shift requires 3k. The strict deficit 3k-(k+2)=2k-2 is positive for every k>=2. This includes cross-trace inputs.',
  'formal_scope':'The pinned relative holomorphic jet complex and its complete fan operation; inherited support argument, not a new microscopic or physical theorem.',
  'proof_sources':proof_sources,
 },
 'unverified_additional_production_results':'The selected fifth-ancestor dimensions 4322 and 1241 are production-native results; this reviewer does not independently regenerate them.',
 'complete_first_image_decision':False,'positive_d5_claim':False,'score_change':0,
 'verifier':{'path':'algorithms/so19_first_image_20261208/verify_inventory.py','sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'dependencies':'Python standard library and git; baseline and registration git objects must be available.','command':'python -B algorithms/so19_first_image_20261208/verify_inventory.py --out /tmp/so19-independent-review.json'},
 'cpu_seconds':time.process_time()-START,
 'inputs':{name:hashlib.sha256((HERE/name).read_bytes()).hexdigest() for name in ['REGISTER.json','SOURCE_MANIFEST.json','character_pilot.py','character-pilot-receipt.json','full_singlet_relation_pilot.py','full-singlet-relation-receipt.json','complete_taylor_inventory.py','complete-taylor-inventory.json','RUN_MANIFEST.json','SOURCE_ORDER_SUPPORT.md','README.md','INDEPENDENT_REVIEW.md']},
}
args.out.write_text(json.dumps(result,indent=2)+'\n')
print('PASS',time.process_time()-START,flush=True)
