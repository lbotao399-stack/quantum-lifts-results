"""Independent exact archive/rank/native Ward checks; no producer imports or FLINT."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import gzip,json,random,resource,time
import numpy as np
HERE=Path(__file__).resolve().parent
start=time.process_time_ns();wall=time.monotonic_ns()
resource.setrlimit(resource.RLIMIT_AS,(1024**3,)*2)
resource.setrlimit(resource.RLIMIT_CPU,(90,95))

def invert(matrix,p):
    n=len(matrix); rows=[[int(x)%p for x in row]+[int(i==j) for j in range(n)] for i,row in enumerate(matrix)]
    determinant=1
    for c in range(n):
        pivot=next(i for i in range(c,n) if rows[i][c])
        if pivot!=c: rows[c],rows[pivot]=rows[pivot],rows[c];determinant=-determinant%p
        v=rows[c][c];determinant=determinant*v%p;scale=pow(v,-1,p)
        rows[c]=[x*scale%p for x in rows[c]]
        for i in range(n):
            if i!=c and rows[i][c]:
                scale=rows[i][c];rows[i]=[(x-scale*y)%p for x,y in zip(rows[i],rows[c])]
    return np.array([r[n:] for r in rows],dtype=np.int64),determinant

def read(directory,entry):
    raw=(directory/entry['file']).read_bytes();assert sha256(raw).hexdigest()==entry.get('sha256',entry.get('file_sha256'))
    decoded=gzip.decompress(raw);assert sha256(decoded).hexdigest()==entry['raw_sha256']
    return np.frombuffer(decoded,dtype='<u2').astype(np.int64)

plan=json.loads((HERE/'plan.json').read_text());p=plan['prime'];root=HERE/'results'
report=json.loads((root/'receipt.json').read_text());digest=report.pop('checkpoint_sha256')
assert digest==sha256(json.dumps(report,sort_keys=True,separators=(',',':')).encode()).hexdigest()
registration=json.loads((HERE/'registration.json').read_text())
for path,expected in registration['pins'].items():assert sha256((HERE/path).read_bytes()).hexdigest()==expected
oldpath=HERE/plan['baseline_receipt'];old=json.loads(oldpath.read_text())
oldvalues=np.concatenate([read(oldpath.parent,b).reshape(-1,1040) for b in old['batches']])
base=oldvalues[old['certificate']['candidate_positions']]
values=[];preimages=[]
for index,row in enumerate(report['completed']):
    assert row['candidate_id']==plan['candidate_order'][index]
    values.append(read(root,row['native_gradient']).reshape(5,4,52))
    preimages.append(read(root,row['middle_preimage']).reshape(5,6,52))
cert=report['certificate'];selected_ids=cert['added_candidate_ids']
selected=np.concatenate([base,np.array([values[i].reshape(1040) for i in selected_ids])])
minor=read(root,cert['minor']).reshape(cert['rank'],cert['rank'])
inverse=read(root,cert['inverse']).reshape(cert['rank'],cert['rank'])
assert np.array_equal(minor,selected[:,cert['functional_positions']])
assert np.array_equal(minor@inverse%p,np.eye(cert['rank'],dtype=np.int64))
assert np.array_equal(inverse@minor%p,np.eye(cert['rank'],dtype=np.int64))
all_vectors=np.concatenate([base,np.asarray(values).reshape(-1,1040)])
coeff=all_vectors[:,cert['functional_positions']]@inverse%p
assert np.array_equal(coeff@selected%p,all_vectors)
# Fresh complete native matrix realization and exact coordinates from pivot entries.
native=json.loads(gzip.decompress((HERE.parent/'f4_resume_20261204/native26.json.gz').read_bytes()))
generators=np.zeros((52,26,26),dtype=np.int64)
for a,entries in enumerate(native['matrices']):
    for i,j,value in entries:generators[a,i,j]=int(value)
flat=generators.reshape(52,676)%p
rref=flat.copy();columns=[]
for c in range(676):
    k=len(columns);nz=np.flatnonzero(rref[k:,c])
    if len(nz)==0:continue
    row=k+int(nz[0]);rref[[k,row]]=rref[[row,k]]
    rref[k]=rref[k]*pow(int(rref[k,c]),-1,p)%p
    for i in range(52):
        if i!=k:rref[i]=(rref[i]-rref[i,c]*rref[k])%p
    columns.append(c)
    if len(columns)==52:break
assert len(columns)==52
coordinate_inverse,_=invert(flat[:,columns],p)
commutator_entry_checks=0;source_checks=0;gauge_checks=0;flavour_checks=0
for point,seed in enumerate(plan['point_seeds']):
    rng=random.Random(seed);coefficients=np.asarray([[rng.randrange(-3,4) for _ in range(52)] for _ in range(20)],dtype=np.int64)
    first=(coefficients[:4]@flat).reshape(4,26,26)%p
    brackets=np.array([(first[i]@first[j]-first[j]@first[i])%p for i,j in combinations(range(4),2)])
    bracket_coordinates=brackets.reshape(6,676)[:,columns]@coordinate_inverse%p
    assert np.array_equal(bracket_coordinates@flat%p,brackets.reshape(6,676));commutator_entry_checks+=6*676
    tangents=np.array([[(g@x-x@g)%p for x in first] for g in generators])
    tangent_coordinates=tangents.reshape(52*4,676)[:,columns]@coordinate_inverse%p
    assert np.array_equal(tangent_coordinates@flat%p,tangents.reshape(52*4,676));commutator_entry_checks+=52*4*676
    tangent_coordinates=tangent_coordinates.reshape(52,208)
    for index,row in enumerate(report['completed']):
        gradient=values[index][point];source=preimages[index][point];scalar=row['scalar_values'][point]
        assert int(np.sum(source*bracket_coordinates))%p==scalar;source_checks+=1
        assert not np.any(tangent_coordinates@gradient.reshape(208)%p);gauge_checks+=52
        contractions=gradient@coefficients[:4].T%p
        for i,weight in enumerate((4,4,4,2)):assert int(contractions[i,i])==weight*scalar%p;flavour_checks+=1
        for j in range(4):
            for i in range(4):
                if i!=j and (j==3 or i<3):assert contractions[j,i]==0;flavour_checks+=1
        assert int(np.trace(contractions))%p==14*scalar%p
answer={'schema':'f4-literal-albert-exact-independent-algebraic-check-v1','passed':True,'production_checkpoint_sha256':digest,
        'rank':cert['rank'],'new_candidates':len(values),'rank_gain':cert['rank']-543,
        'inverse_product_entries':2*cert['rank']**2,'sampled_row_reconstruction_entries':all_vectors.size,
        'native_commutator_entries_independently_reconstructed':commutator_entry_checks,
        'source_Q0_checks':source_checks,'full_native_gauge_checks':gauge_checks,'flavour_checks':flavour_checks,
        'native_gradient_coordinates_retained':len(values)*1040,'middle_preimage_coordinates_retained':len(values)*1560,
        'no_producer_evaluator_imported':True,'no_elimination_library_used':True,
        'scope':'Exact rank and native algebraic checks of saved data. Separate independent tensor differentiation is an additional review obligation, not claimed by this checker.',
        'CPU_ns':time.process_time_ns()-start,'wall_ns':time.monotonic_ns()-wall,'peak_RSS_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024}
(HERE/'verification.json').write_text(json.dumps(answer,sort_keys=True,indent=2)+'\n');print(json.dumps(answer),flush=True)
