"""Complete joint matter compatibility for the eight unsolved 1006 incident types.
Every ghost column is audited; constraints on the same five old coordinates
are combined before testing the prescribed three-parameter family.
This is not the full differentiated-scalar coupling.
"""
import argparse,json,sys
from pathlib import Path
from fractions import Fraction as F
from flint import fmpq_mat as Mat
from review_actual_type_matter import check
sys.set_int_max_str_digits(0)
WANTED={"0006":(37,2),"0015":(44,1),"0024":(39,3),"0104":(118,1),
        "1014":(100,3),"1015":(16,1),"1104":(51,2),"2004":(113,3)}
def main():
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path);p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    family=json.loads(Path(__file__).with_name("actual-old-affine-family.json").read_text())
    V=Mat([list(map(str,v)) for v in [family["particular_for_ratio"],*family["old_homogeneous_basis"]]]).transpose()
    assert V.nrows()==5 and V.ncols()==3 and V.rank()==3
    by={}
    for file in sorted(a.root.rglob("type-matter-receipt.json")):
        rec=check(file)
        t="".join(map(str,rec["terminal"]))
        assert t in WANTED
        ns,ng=WANTED[t]
        j=rec["ghost_column"]
        assert rec["ghost_columns"]==ng and 0<=j<ng
        assert (t,j) not in by
        raw=json.loads(file.read_text())
        assert raw["scalar_standard_words"]-raw["ward_rank"]==ns
        by[t,j]=rec
    expected={(t,j) for t,(_,ng) in WANTED.items() for j in range(ng)}
    assert set(by)==expected
    constraints=[row for rec in by.values() for row in rec["constraints"]]
    C=Mat(constraints) if constraints else Mat(0,5)
    E=C*V
    R,rank=E.rref()
    pivot=[next(j for j in range(3) if R[i,j]) for i in range(rank)]
    free=[j for j in range(3) if j not in pivot]
    B=Mat(3,len(free))
    for k,j in enumerate(free):
        B[j,k]=1
        for i,l in enumerate(pivot):B[l,k]=-R[i,j]
    assert E*B==Mat(E.nrows(),B.ncols()) and B.rank()==3-rank
    # Independent check on every original old relation in rational arithmetic.
    for row in constraints:
        for j in range(B.ncols()):
            assert sum(F(str(row[i]))*sum(F(str(V[i,k]))*F(str(B[k,j])) for k in range(3)) for i in range(5))==0
    def serial(M):return [[str(M[i,j]) for j in range(M.ncols())] for i in range(M.nrows())]
    out={"scope":"all eight unsolved incident matter types of 1006; no differentiated-scalar or higher-page decision",
         "records":[by[t,j] for t,j in sorted(by)],
         "all_expected_columns_present":True,"old_constraint_rank":C.rank(),
         "prescribed_family_constraint_rank":rank,"prescribed_family_constraints":serial(R)[:rank],
         "allowed_prescribed_parameter_basis":serial(B),
         "nonzero_prescribed_scale_possible":any(B[0,j] for j in range(B.ncols())),
         "all_old_homogeneous_directions_admissible":all(not E[i,j] for i in range(E.nrows()) for j in (1,2)),
         "exact_original_residual_checks":sum(x["exact_residual_checks"] for x in by.values()),
         "score_credit":0}
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2))
if __name__=="__main__":main()
