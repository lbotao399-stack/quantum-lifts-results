"""Complete 1015 affine system by exact Ward substitution, not a projector.
Every literal unknown and equation is retained in the output witnesses.
The Ward part is solved first by invertible row operations and exact
back substitution. The original 16 free scalar coordinates and five
old coordinates parameterize the entire Ward kernel, with no selection.
"""
import json,sys,argparse
from pathlib import Path
from flint import fmpq,nmod_mat
import ACTUAL_TYPE_MATTER as m
sys.set_int_max_str_digits(0)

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
        if ii%2000==0:print('echelon',ii,len(piv),flush=True)
    return piv

def modrank(A,p):
    if any(int(v.denominator)%p==0 for r in A for v in r):return None
    return nmod_mat([[int(v.numerator)*pow(int(v.denominator),-1,p)%p for v in r] for r in A],p).rank()

def main():
    p=argparse.ArgumentParser()
    p.add_argument('receipt',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args()
    rec=json.loads(a.receipt.read_text())
    assert rec['status']=='actual_rhs_assembled' and rec['terminal']==[1,0,1,5]
    assert rec['scalar_standard_words']==15511 and rec['ward_rank']==15495
    t=(-1,0,-1,-5);basis=sorted(m.triples(t));ix={q:i for i,q in enumerate(basis)}
    N=len(basis);assert len(ix)==N==15511
    wards=[];labels=[]
    for e,count in zip(m.data['raising'],rec['ward_source_counts']):
        source=m.minus(t,m.weights[e])
        pp=sorted(m.triples(source))
        assert len(pp)==count[1]==len(set(pp))
        for q in pp:
            raw={}
            for j,w0 in enumerate(q):
                for w1,v in m.action(w0,e).items():
                    m.canonical_add(raw,q[:j]+(w1,)+q[j+1:],v)
            z=m.strow(raw)
            assert z==m.ward(q,e)
            wards.append({ix[k]:v for k,v in z.items()})
            labels.append(['ward',e,q])
    assert len(wards)==32851
    piv=echelon(sorted(wards,key=len));assert len(piv)==15495
    free=[j for j in range(N) if j not in piv];s=len(free);assert s==16
    fi={j:i for i,j in enumerate(free)}
    W={j:[fmpq(i==fi[j]) for i in range(s)] for j in free}
    for j,row in sorted(piv.items(),reverse=True):
        v=[fmpq(0)]*s
        for k,t0 in row.items():
            if k==j:continue
            for i,x in enumerate(W[k]):
                if x:v[i]-=t0*x
        W[j]=v
    assert len(W)==N
    def apply(row):
        v=[fmpq(0)]*s
        for k,t0 in row.items():
            for i,x in enumerate(W[k]):
                if x:v[i]+=fmpq(str(t0))*x
        return v
    for row in wards:assert not any(apply(row))
    print('WARD_RESIDUALS',len(wards)*s,flush=True)
    S=m.split_rows();assert S==m.independent_split()
    matter=sorted(m.all_matter(t));assert len(matter)==8438
    left=[];R=[];original=list(wards)
    for (i,j,x,y),rhs in zip(matter,rec['actual_rhs'],strict=True):
        raw={}
        for z,v in S[52*i+j].items():m.canonical_add(raw,(x,y,z),v)
        z=m.strow(raw);assert m.poly(z)==m.poly(raw)
        row={ix[k]:v for k,v in z.items()}
        left.append(row)
        R.append(apply(row)+[-4*fmpq(v) for v in rhs])
        original.append(dict(row,**{}) | {N+k:-4*fmpq(v) for k,v in enumerate(rhs) if fmpq(v)})
        labels.append(['matter',(i,j,x,y)])
    cp=echelon([{j:v for j,v in enumerate(row) if v} for row in R])
    rank=len(cp);left_rank=sum(j<s for j in cp)
    primes=(1000003,1000033,1000037,1048571)
    ranks={str(p):modrank(R,p) for p in primes}
    left_ranks={str(p):modrank([row[:s] for row in R],p) for p in primes}
    assert max(v for v in ranks.values() if v is not None)==rank
    assert max(v for v in left_ranks.values() if v is not None)==left_rank
    redfree=[j for j in range(s+5) if j not in cp]
    fullfree=[free[j] if j<s else N+j-s for j in redfree]
    witnesses=[];old_vectors=[]
    for j in redfree:
        v=[fmpq(i==j) for i in range(s+5)]
        for k,row in sorted(cp.items(),reverse=True):
            v[k]=-sum(t0*v[l] for l,t0 in row.items() if l!=k)
        assert all(sum(a*b for a,b in zip(row,v))==0 for row in R)
        x=[sum(a*b for a,b in zip(W[i],v[:s])) for i in range(N)]+v[s:]
        assert all(x[k]==(k==fullfree[len(witnesses)]) for k in fullfree)
        assert all(not sum(fmpq(str(t0))*x[k] for k,t0 in row.items()) for row in original)
        witnesses.append([[k,str(y)] for k,y in enumerate(x) if y])
        old_vectors.append(v[s:])
    constraints=[{str(k-s):str(v) for k,v in row.items()} for j,row in sorted(cp.items()) if j>=s]
    family=json.loads(Path(__file__).with_name('actual-old-affine-family.json').read_text())
    assert family['old_kernel_sha256']==rec['kernel_sha256']
    F=[list(map(fmpq,family['particular_for_ratio']))]+[list(map(fmpq,v)) for v in family['old_homogeneous_basis']]
    C=[[sum(row.get(k+s,0)*v[k] for k in range(5)) for v in F] for j,row in sorted(cp.items()) if j>=s]
    AP=echelon([{i:v for i,v in enumerate(row) if v} for row in C])
    AF=[]
    for j in range(3):
        if j in AP:continue
        v=[fmpq(i==j) for i in range(3)]
        for k,row in sorted(AP.items(),reverse=True):v[k]=-sum(t0*v[l] for l,t0 in row.items() if l!=k)
        assert all(sum(a*b for a,b in zip(row,v))==0 for row in C)
        AF.append(v)
    rec.update(status='complete_exact_type_system',left_rank=15495+left_rank,
        augmented_rank=15495+rank,reduced_augmented_rank=rank,reduced_left_rank=left_rank,
        independent_reduced_modular_ranks=ranks,independent_reduced_left_modular_ranks=left_ranks,
        exact_ward_basis_residuals=len(wards)*s,full_free_coordinates=fullfree,
        old_constraints=constraints,
        all_old_homogeneous_and_admissible_directions=[list(map(str,v)) for j,v in zip(redfree,old_vectors) if j>=s],
        all_kernel_witnesses=witnesses,nonzero_rhs_rows=sum(any(fmpq(x) for x in row) for row in rec['actual_rhs']),
        exact_full_residual_checks=len(original)*len(witnesses),basis=basis,row_labels=labels,
        original_rows=[[[j,str(v)] for j,v in sorted(row.items())] for row in original],
        prescribed_affine_constraints=[[str(x) for x in row] for row in C],
        prescribed_affine_kernel=[[str(x) for x in row] for row in AF],
        prescribed_nonzero_scale_survives=any(row[0] for row in AF))
    a.output.write_text(json.dumps(rec,indent=2)+'\n')
    print('1015_AFFINE_COMPLETE',rec['left_rank'],rec['augmented_rank'],len(witnesses),
          rec['exact_full_residual_checks'],rec['prescribed_nonzero_scale_survives'],flush=True)
if __name__=='__main__':main()
