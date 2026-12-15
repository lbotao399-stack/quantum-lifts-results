"""Independent exact residual and full-column completeness audit of matter receipts."""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
from flint import nmod_mat

def exact_rank5(rows):
    a=[list(map(F,row)) for row in rows]
    r=0
    for j in range(5):
        k=next((i for i in range(r,len(a)) if a[i][j]),None)
        if k is None:continue
        a[r],a[k]=a[k],a[r]
        v=a[r][j];a[r]=[x/v for x in a[r]]
        for i in range(r+1,len(a)):
            v=a[i][j];a[i]=[x-v*y for x,y in zip(a[i],a[r])]
        r+=1
    return r

def check(path):
    a=json.loads(path.read_text())
    assert a['status']=='complete_exact_type_system' and a['score_credit']==0
    n=a['scalar_standard_words']
    rows=[{int(j):F(x) for j,x in r} for r in a['original_rows']]
    assert len(rows)==sum(x[1] for x in a['ward_source_counts'])+a['literal_matter_rows']
    assert len(a['basis'])==n and len(a['row_labels'])==len(rows)
    assert all(all(0<=j<n+5 for j in r) for r in rows)
    witnesses=[{int(j):F(x) for j,x in v} for v in a['all_kernel_witnesses']]
    f=a['full_free_coordinates']
    assert len(set(f))==len(f)==len(witnesses)
    for i,v in enumerate(witnesses):
        assert all(v.get(j,0)==(i==k) for k,j in enumerate(f))
        for row in rows:
            assert sum(x*v.get(j,0) for j,x in row.items())==0
    # A fresh prime; exact witnesses certify the upper rank.
    p=1000037
    assert all(x.denominator%p for row in rows for x in row.values())
    mat=nmod_mat(len(rows),n+5,p)
    for i,row in enumerate(rows):
        for j,x in row.items():mat[i,j]=x.numerator*pow(x.denominator,-1,p)%p
    rank=mat.rank()
    assert rank==n+5-len(f)==a['augmented_rank']
    # Every old coefficient is unconstrained precisely when the complete
    # kernel's old-coordinate span has rank five. Compute it independently.
    old=nmod_mat(len(witnesses),5,p)
    for i,v in enumerate(witnesses):
        for j in range(5):
            x=v.get(n+j,F(0))
            assert x.denominator%p
            old[i,j]=x.numerator*pow(x.denominator,-1,p)%p
    old_rank=old.rank()
    old_vectors=[[v.get(n+j,F(0)) for j in range(5)] for v in witnesses]
    assert exact_rank5(old_vectors)==old_rank
    constraints=[[F(row.get(str(j),0)) for j in range(5)] for row in a['old_constraints']]
    assert exact_rank5(constraints)==len(constraints)==5-old_rank
    assert all(sum(x*y for x,y in zip(row,v))==0 for row in constraints for v in old_vectors)
    assert a['left_rank']==rank-(5-old_rank)
    assert a['exact_full_residual_checks']==len(rows)*len(witnesses)
    # Check the five RHS columns against original ordered matter rows.
    rhs=a['actual_rhs'];assert len(rhs)==a['literal_matter_rows']
    assert all(not any(j>=n for j in row) for row in rows[:-len(rhs)]) if rhs else True
    for row,v in zip(rows[-len(rhs):],rhs):
        assert [row.get(n+j,0) for j in range(5)]==[-4*F(x) for x in v]
    return {'terminal':a['terminal'],'ghost_column':a['ghost'].get('column',0),
            'ghost_columns':a['ghost'].get('complete_columns',1),
            'coordinates':n,'rows':len(rows),'rank':rank,'old_rank':old_rank,
            'exact_residual_checks':len(rows)*len(witnesses), 'constraints':[[str(v) for v in row] for row in constraints]}

def main():
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('--expected-types',type=int);a=p.parse_args()
    files=sorted(a.root.rglob('type-matter-receipt.json'));assert files
    records=[check(f) for f in files]
    by={}
    for x in records:by.setdefault(tuple(x['terminal']),[]).append(x)
    for t,rs in by.items():
        assert {x['ghost_column'] for x in rs}==set(range(rs[0]['ghost_columns']))
        assert len(rs)==rs[0]['ghost_columns']
    if a.expected_types is not None:assert len(by)==a.expected_types
    combined=[row for x in records for row in x['constraints']]
    print(json.dumps({'common_old_dimension':5-exact_rank5(combined),'records':records,'exact_residual_checks':sum(x['exact_residual_checks'] for x in records),
                      'all_types_column_complete':True,'score_credit':0},indent=2))
if __name__=='__main__':main()
