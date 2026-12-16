"""Resume the actual 1202 affine membership test without recomputing old words.
All Ward and ordered matter equations are retained. Row operations are exact.
The previous job already independently checked the polynomial identities of all
24821 literal left rows. This driver checks all reconstructed row residuals.
"""
import hashlib,json,sys,zipfile,gzip
from pathlib import Path
from flint import fmpq, nmod_mat
from ACTUAL_TYPE_MATTER import *
sys.set_int_max_str_digits(0)
z=zipfile.ZipFile(sys.argv[1])
b=z.read('0/type-matter-receipt.json')
assert hashlib.sha256(b).hexdigest()=='c40944b8b3c40c1a7edb3e705d25ea6ba6cfbd0cc589f1303b17fe7d988e0331'
receipt=json.loads(b)
assert receipt['status']=='actual_rhs_assembled' and receipt['terminal']==[1,2,0,2]
assert receipt['ward_rank']==9784 and len(receipt['actual_rhs'])==4814
target=(-1,-2,0,-2)
basis=sorted(triples(target)); ix={q:i for i,q in enumerate(basis)}
N=len(basis);assert N==9813
def reduce_row(row,piv):
    # A forward row elimination, not a projection of the domain.
    out={}
    while row:
        k=min(row);v=row[k]
        if k not in piv:
            out[k]=row.pop(k);continue
        for j,t in piv[k].items():
            a=row.get(j,0)-v*t
            if a:row[j]=a
            elif j in row:del row[j]
    return out
def echelon(rows):
    piv={}
    for ii,row in enumerate(rows):
        row={j:fmpq(str(v)) for j,v in row.items() if v}
        while row:
            k=min(row);v=row[k]
            if k not in piv:
                piv[k]={j:t/v for j,t in row.items()}
                break
            for j,t in piv[k].items():
                a=row.get(j,0)-v*t
                if a:row[j]=a
                elif j in row:del row[j]
        if ii%1000==0:print('echelon',ii,len(piv),flush=True)
    return piv
wards=[]
for e,count in zip(data['raising'],receipt['ward_source_counts']):
    source=minus(target,weights[e])
    pp=sorted(triples(source));assert len(pp)==count[1] and len(set(pp))==len(pp)
    for cols in pp:
        raw={}
        for p,w0 in enumerate(cols):
            for w1,v in action(w0,e).items():
                canonical_add(raw,cols[:p]+(w1,)+cols[p+1:],v)
        wards.append({ix[q]:v for q,v in strow(raw).items()})
assert len(wards)==20007
print('WARD_ROWS_READY',flush=True)
# Stable sparsity order limits coefficient growth; all rows enter.
piv=echelon(sorted(wards,key=len));assert len(piv)==9784
free=[j for j in range(N) if j not in piv];assert len(free)==29
fi={j:i for i,j in enumerate(free)}
print('WARD_RANK',len(piv),flush=True)
# Exact complete back substitution of all 29 independent Ward directions.
# Free coordinates are unit vectors, so independence is immediate.
W={j:[fmpq(i==fi[j]) for i in range(29)] for j in free}
for j,row in sorted(piv.items(),reverse=True):
    v=[fmpq(0)]*29
    for k,t in row.items():
        if k==j:continue
        for i,x in enumerate(W[k]):
            if x:v[i]-=t*x
    W[j]=v
assert len(W)==N
def apply(row):
    v=[fmpq(0)]*29
    for k,t in row.items():
        for i,x in enumerate(W[k]):
            if x:v[i]+=fmpq(str(t))*x
    return v
for row in wards:assert not any(apply(row))
print('WARD_RESIDUALS',len(wards)*29,flush=True)
# Preserve the complete checked basis before subsequent inhomogeneous work.
with gzip.open(str(Path(sys.argv[2]).with_name('ward-basis.json.gz')),'wt') as f:
    json.dump({'basis':basis,'free':free,'vectors':[[str(x) for x in W[i]] for i in range(N)],'rank':9784,'residual_checks':len(wards)*29},f)
S=split_rows();assert S==independent_split()
matter=sorted(all_matter(target));assert len(matter)==4814
rows=[];left=[]
for (i,j,x,y),rhs in zip(matter,receipt['actual_rhs']):
    raw={}
    for t,v in S[52*i+j].items():canonical_add(raw,(x,y,t),v)
    z={ix[q]:v for q,v in strow(raw).items()};left.append(z)
    rows.append(apply(z)+[-4*fmpq(v) for v in rhs])
# Independent direct modular elimination on all reduced rows.
def modrank(A,p):
    if any(int(v.denominator)%p==0 for r in A for v in r):return None
    return nmod_mat([[int(v.numerator)*pow(int(v.denominator),-1,p)%p for v in r] for r in A],p).rank()
cp=echelon([{i:v for i,v in enumerate(r) if v} for r in rows])
left_rank=sum(j<29 for j in cp)
# The previous rank-29 expectation was caused by a copy-major indexing error.
# Independent seed-major factor assembly and four modular checks give rank 20.
assert left_rank==20, (left_rank,len(cp))
rank=len(cp)
ranks={str(p):modrank(rows,p) for p in (1000003,1000033,1000037,1048571)}
assert max(v for v in ranks.values() if v is not None)==rank
left_ranks={str(p):modrank([r[:29] for r in rows],p) for p in (1000003,1000033,1000037,1048571)}
assert max(v for v in left_ranks.values() if v is not None)==left_rank
assert all(v is None or v<=left_rank for v in left_ranks.values())
free_reduced=[j for j in range(34) if j not in cp]
assert len([j for j in free_reduced if j<29])==9
directions=[];witnesses=[]
for j in free_reduced:
    v=[fmpq(i==j) for i in range(34)]
    for k,row in sorted(cp.items(),reverse=True):
        v[k]=-sum(t*v[l] for l,t in row.items() if l!=k)
    assert all(sum(a*b for a,b in zip(r,v))==0 for r in rows)
    assert all(v[k]==(k==j) for k in free_reduced)
    # Lift the complete kernel to the literal native scalar coordinates.
    x=[sum(a*b for a,b in zip(W[i],v[:29])) for i in range(N)]
    for r in wards:assert sum(fmpq(str(t))*x[k] for k,t in r.items())==0
    for r,rhs in zip(left,receipt['actual_rhs']):
        assert sum(int(t)*x[k] for k,t in r.items())==4*sum(fmpq(a)*b for a,b in zip(rhs,v[29:]))
    directions.append([str(t) for t in v[29:]])
    witnesses.append([str(t) for t in x])
result={'status':'complete_exact_type_system','terminal':[1,2,0,2],
 'scope':'1202 only, before global differentiated-scalar coupling',
 'scalar_rank':9784+left_rank,'ward_rank':9784,'reduced_left_rank':left_rank,'reduced_augmented_rank':rank,
 'scalar_homogeneous_dimension':29-left_rank,'complete_free_reduced_coordinates':free_reduced,
 'independent_reduced_left_modular_ranks':left_ranks,
 'augmented_rank':9784+rank,'independent_reduced_modular_ranks':ranks,
 'old_constraints':[{str(k-29):str(v) for k,v in row.items()} for j,row in sorted(cp.items()) if j>=29],
 'all_old_homogeneous_and_admissible_directions':[v for j,v in zip(free_reduced,directions) if j>=29],
 'all_kernel_old_coordinates':directions,
 'native_scalar_witnesses':witnesses,'native_scalar_basis':basis,
 'exact_ward_basis_residuals':20007*29,
 'exact_full_residual_checks':24821*len(directions),'score_credit':0}
# Check the actual prescribed ray plus both old homogeneous directions.
# The scale is nonzero but not fixed numerically; a homogeneous constraint
# with no admissible nonzero first coordinate is a local obstruction.
family=json.loads(Path(__file__).with_name('actual-old-affine-family.json').read_text())
F=[list(map(fmpq,family['particular_for_ratio']))]+[list(map(fmpq,v)) for v in family['old_homogeneous_basis']]
C=[[sum(row.get(k+29,0)*v[k] for k in range(5)) for v in F] for j,row in sorted(cp.items()) if j>=29]
AP=echelon([{i:v for i,v in enumerate(r) if v} for r in C])
AF=[]
for j in range(3):
    if j in AP:continue
    v=[fmpq(i==j) for i in range(3)]
    for k,row in sorted(AP.items(),reverse=True):v[k]=-sum(t*v[l] for l,t in row.items() if l!=k)
    assert all(sum(a*b for a,b in zip(row,v))==0 for row in C)
    AF.append(v)
result['prescribed_affine_constraints']=[[str(x) for x in row] for row in C]
result['prescribed_affine_kernel']=[[str(x) for x in row] for row in AF]
result['prescribed_nonzero_scale_survives']=any(row[0] for row in AF)
Path(sys.argv[2]).write_text(json.dumps(result,indent=2)+'\n')
print('COMPLETE_1202',json.dumps({k:v for k,v in result.items() if k not in ('native_scalar_witnesses','native_scalar_basis')}),flush=True)
