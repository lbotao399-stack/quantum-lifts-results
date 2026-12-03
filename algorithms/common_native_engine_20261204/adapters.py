#!/usr/bin/env python3
"""Three native codecs produce one complete characteristic-zero certificate.

Native polynomial dictionaries are content-addressed references. The matrix,
grading, complete row coverage, cycles and full dual interface is identical.
"""
from fractions import Fraction
from pathlib import Path
import argparse,gzip,hashlib,json,shutil,time
from flint import fmpq_mat,nmod_mat

HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):
    p=Path(p);raw=p.read_bytes();return json.loads(gzip.decompress(raw) if p.suffix=='.gz' else raw)
def write(p,obj):
    data=(json.dumps(obj,separators=(',',':'),sort_keys=True)+'\n').encode()
    Path(p).write_bytes(gzip.compress(data,mtime=0) if str(p).endswith('.gz') else data)
def ref(p):return dict(path=str(Path(p).relative_to(ROOT)),sha256=sha(p))
def pointer(p,key):return dict(**ref(p),json_pointer=key)
def q(x):return Fraction(str(x))
def rational(rows,width):
    m=fmpq_mat(len(rows),width)
    for i,row in enumerate(rows):
        for j,n,d in row:m[i,j]=str(Fraction(n,d))
    return m
def sparse(m):return [[[j,q(m[i,j]).numerator,q(m[i,j]).denominator] for j in range(m.ncols()) if m[i,j]] for i in range(m.nrows())]
def dense(values):return fmpq_mat([[str(Fraction(x)) for x in row] for row in values])
def mod(rows,width,p=1000003):
    m=nmod_mat(len(rows),width,p)
    for i,row in enumerate(rows):
        for j,n,d in row:m[i,j]=n*pow(d,-1,p)%p
    return m
def pivots(a):
    reduced,rank=a.rref();return [next(j for j in range(reduced.ncols()) if reduced[i,j]) for i in range(rank)]
def space(name,dim,grade,codec,source,**kw):
    return dict(id=name,dimension=dim,field='Q',grade=grade,frame_id=name+'-native-frame-v1',
        complete=True,basis_codec=codec,basis_source=source,**kw)
def mapping(name,a,b,rows):
    assert len(rows)==a['dimension']
    return dict(id=name,source=a['id'],target=b['id'],source_frame=a['frame_id'],target_frame=b['frame_id'],field='Q',
        source_grade=a['grade'],target_grade=b['grade'],row_ids=list(range(a['dimension'])),rows=rows)
def certificate(group,spaces,maps,distinguished,reps,duals,proof,inputs,receipt):
    return dict(schema='common-exact-complex-v1',group=group,field='Q',complex_kind='native cochain subcomplex at explicitly fixed charges',
        spaces=spaces,maps=maps,distinguished=distinguished,cycles=reps,full_duals=duals,
        completeness=proof,inputs=inputs,native_regeneration=receipt,
        homogeneous_corrections='This import is classical. Every coordinate of each native input/output block is retained; no correction parameter is frozen.',
        quantum_chains=[],physical_comparison_claim=False)

def bind_independent(result,name,expected):
    path=HERE/name;receipt=read(path)
    for key,value in expected.items():assert receipt[key]==value,(name,key)
    result['inputs'].append(ref(path))
    result.setdefault('independent_native_checks',[]).append(dict(receipt=ref(path),required_fields=expected))

def so11(work):
    base=ROOT/'algorithms/fortuitous_duals_20261123/so11';raw=read(work/'complete_scalar_relation_quotient.json')
    # Timing fields differ; every mathematical field must match the public packet.
    old=read(base/'complete_scalar_relation_quotient.json')
    for key in ['source_basis_probe_matrix','terminal_basis_probe_matrix','Q0_relation_matrix_on_probes','source_relation_basis_indices','dual_coefficients']:
        assert raw[key]==old[key]
    receipt=read(work/'FULL_REPLAY_RECEIPT.json');assert receipt['passed'] and receipt['fresh_predecessor_circuits']==21 and receipt['fresh_terminal_circuits']==3
    assert receipt['all21_source_Q0_projection_comparisons'] and receipt['source_relation_dimension']==21 and receipt['terminal_relation_dimension']==17 and receipt['rational_Q0_rank']==16
    write(HERE/'SO11-native-replay.json',receipt)
    native_map=dense(raw['Q0_relation_matrix_on_probes'])*dense(raw['terminal_basis_probe_matrix']).inv()
    a=space('SO11-I14',21,{'Y':14,'theta':[5,5,5]},'signed-Gram-relation-recipes',ref(base/'complete_scalar_relation_quotient.json'),basis_pointer='/input_receipts',relations='Gram determinant size12 in11 colours; character-complete dimension21.')
    b=space('SO11-I15',17,{'Y':15,'theta':[5,5,5]},'Q0-images-plus-Gram-cycle',ref(base/'complete_scalar_relation_quotient.json'),basis_pointer='/terminal_basis_Q0_source_indices',relations='Complete terminal relation space:16 exact classical images and the projected Gram cycle, character dimension17.')
    c=space('SO11-I16',0,{'Y':16,'theta':[5,5,5]},'empty',None,relations='No native content at this length and charge.')
    result=certificate('SO11',[a,b,c],[mapping('Q0-I14',a,b,sparse(native_map)),mapping('Q0-I15',b,c,[[] for _ in range(17)])],b['id'],[[[16,1,1]]],[[[16,1,1]]],
        'All21 signed Gram sources and3 terminal circuits regenerated; independent characters fix dimensions21 and17. Both full rational probe matrices are invertible. The complete Q0 map is transported by the exact inverse terminal frame. All required source/terminal minor entries were regenerated.',
        [ref(base/'complete_scalar_relation_quotient.json'),ref(HERE/'SO11-native-replay.json')],dict(receipt=ref(HERE/'SO11-native-replay.json'),all_required_minor_entries_rebuilt=True))
    result['finite_identity_frames']=[dict(space=a['id'],matrix=[[str(q(x)) for x in row] for row in raw['source_basis_probe_matrix']],frame_type='exact rational trace-coefficient frame'),
        dict(space=b['id'],matrix=[[str(q(x)) for x in row] for row in raw['terminal_basis_probe_matrix']],frame_type='exact rational trace-coefficient frame')]
    bind_independent(result,'SO11-independent-frames.json',dict(passed=True,source_basis_entries_rebuilt=441,terminal_basis_entries_rebuilt=289,native_Q0_frame_entries_rebuilt=357,all_required_minor_entries_rebuilt=True))
    write(HERE/'SO11-common.json.gz',result)
    return dict(group='SO11',dimensions=[21,17,0],cohomology=1)

def su3(work,receipt_path):
    base=ROOT/'algorithms/su3_generator_20261124/certificate'
    # Work is either its freshly exported certificate directory or baseline;
    # require a successful fresh native receipt and matching mathematical bytes.
    receipt=read(receipt_path)
    for key in ['clean_source_rebuild','source_enumeration_rebuilt','all_finite_relations_reconstructed','all_native_polynomial_maps_reconstructed','independent_full_polynomial_residual_verified']:
        assert receipt[key] is True,('incomplete native receipt',key)
    assert all(s['exit_code']==0 for s in receipt['stages']) and len(receipt['stages'])>=10
    for name in ['basis.json.gz','frames.json.gz','maps.json.gz']:
        assert sha(work/name)==sha(base/name),(name,'fresh mathematical bytes mismatch')
        assert receipt['bit_identical_core_artifacts'][name]==sha(work/name)
    write(HERE/'SU3-native-replay.json',receipt)
    basis=read(work/'basis.json.gz');frames=read(work/'frames.json.gz');maps=read(work/'maps.json.gz');g=read(base/'generator.json.gz')
    inc=maps['6']['finite'];out=maps['7']['finite'];cycles=g['finite_proper']+[g['representative']]
    assert len(cycles)==34
    # The33 inherited polynomials enter only as explicit candidate cycles.
    # Their proper-product membership and the114 historical factor maps are
    # neither needed nor imported. Closure, independence and all duals are
    # verified directly in the full native complex.
    indices=pivots(mod(inc,1896).transpose());assert len(indices)==825
    independent=[inc[i] for i in indices]+cycles
    columns=pivots(mod(independent,1896));assert len(columns)==859
    restricted=fmpq_mat(859,859);lookup={j:k for k,j in enumerate(columns)}
    for i,row in enumerate(independent):
        for j,n,d in row:
            if j in lookup:restricted[i,lookup[j]]=str(Fraction(n,d))
    rhs=fmpq_mat(859,34)
    for j in range(34):rhs[825+j,j]=1
    solution=restricted.solve(rhs)
    duals=[[[columns[i],q(solution[i,j]).numerator,q(solution[i,j]).denominator] for i in range(859) if solution[i,j]] for j in range(34)]
    spaces=[];identity_frames=[]
    for y,dim in [(6,1169),(7,1896),(8,1588)]:
        chosen=maps[str(y)]['source_basis'] if y<8 else maps['7']['target_basis']
        spaces.append(space('SU3-Y'+str(y),dim,{'Y':y,'flavour':[3,0,0],'dotted':[4,4],'dotted_spin':0,'charge_conjugation':-1},
            'divided-full-jet-oriented-traces',ref(base/'basis.json.gz'),basis_pointer='/cochains/'+str(y),native_basis_indices=chosen,
            finite_relations_source=ref(base/'frames.json.gz'),finite_relations_pointer='/'+str(y),stable_dimension=len(basis['cochains'][str(y)])))
        assert len(chosen)==dim
        identity_frames.append(dict(space='SU3-Y'+str(y),frames_reference=pointer(base/'frames.json.gz','/'+str(y)),codec='complete-rational-finite-coordinate-frames'))
    result=certificate('SU3',spaces,[mapping('Q0-Y6',spaces[0],spaces[1],inc),mapping('Q0-Y7',spaces[1],spaces[2],out)],spaces[1]['id'],cycles,duals,
        'All stable/native cochains,54 complete finite frames and both native maps rebuilt. Independent character dimensions are1169,1896,1588. Ranks825 and1037,34 exact cycles with34 full normalized duals, prove complete classical cohomology. No proper-product classification is imported.',
        [ref(base/name) for name in ['basis.json.gz','frames.json.gz','maps.json.gz','generator.json.gz']]+[ref(HERE/'SU3-native-replay.json')],
        dict(receipt=ref(HERE/'SU3-native-replay.json'),all_required_minor_entries_rebuilt=True,excluded_historical_factor_matrices=114))
    result['finite_identity_frames']=identity_frames
    result['exclusions']=['proper-product quotient','primitive-generator status','historical114 factor-sector matrices']
    for y,entry in zip([6,7],result['maps']):
        del entry['rows'];entry['rows_reference']=pointer(base/'maps.json.gz','/'+str(y)+'/finite')
    bind_independent(result,'SU3-independent-frames.json',dict(status='passed',complete_frames_reconstructed=54,all_minor_entries_reconstructed=873523,all_native_basis_polynomials=4653,independent_native_evaluation=True))
    write(HERE/'SU3-common.json.gz',result)
    return dict(group='SU3',dimensions=[1169,1896,1588],cohomology=34,full_duals=34)

def g2():
    path=HERE/'G2-endpoint-import.json';raw=read(path);assert raw['all_required_minor_entries_rebuilt']
    a=space('G2-spin10',0,{'spin':10,'theta':[5,5,5],'Y':5},'empty',None,relations='Complete content/character count vanishes.')
    b=space('G2-spin9',10,{'spin':9,'theta':[5,5,5],'Y':6},'rational-BMN-traces',ref(path),basis_pointer='/source_basis',relations='Complete native basis; source rank10 is proved by its outgoing minor and character dimension10.')
    c=space('G2-spin8',82,{'spin':8,'theta':[5,5,5],'Y':7},'rational-BMN-traces',ref(path),basis_pointer='/target_basis',relations='Complete native basis with exact rational82 frame and character dimension82.')
    result=certificate('G2',[a,b,c],[mapping('Q0-spin10',a,b,[]),mapping('Q0-spin9',b,c,raw['map_rows'])],b['id'],[],[],
        raw['finite_relations']['proof'],[ref(path)]+[dict(path=k,sha256=v) for k,v in raw['hashes'].items()],
        dict(receipt=ref(path),all_required_minor_entries_rebuilt=True,reconstructed_archived_minor_entries=100,reconstructed_target_frame_entries=15580))
    result['finite_identity_frames']=[dict(space=c['id'],matrix=[[str(Fraction(n,d)) for n,d in row] for row in raw['rational_target_minor']],frame_type='exact rational polynomial-evaluation frame')]
    result['source_rank_minor']=dict(prime=raw['prime'],minor=raw['original_minor'],determinant=raw['original_minor_determinant'],all_entries_rebuilt=True)
    result['exclusions']=['Other source minors of the G2(5,5,5) column','A complete larger-column reconstruction']
    bind_independent(result,'independent-g2-import.json',dict(passed=True,all_rational_frame_entries_rebuilt=6724,all_source_map_frame_coordinates_rebuilt=820,native_nilpotence_on_all10_sources=True))
    write(HERE/'G2-common.json.gz',result)
    return dict(group='G2',dimensions=[0,10,82],cohomology=0)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('group',choices=['SU3','SO11','G2']);p.add_argument('--work',type=Path);p.add_argument('--receipt',type=Path);a=p.parse_args();t=time.monotonic()
    result=su3(a.work,a.receipt) if a.group=='SU3' else so11(a.work) if a.group=='SO11' else g2()
    result['seconds']=time.monotonic()-t;print(json.dumps(result),flush=True)
