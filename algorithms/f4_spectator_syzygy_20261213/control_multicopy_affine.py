"""Deterministic affine assembly controls using every actual full F4 Gram.
The synthetic local matter equations deliberately allow, obstruct, or
restrict the old directions. They are algorithm controls only.
"""
import argparse,json
from pathlib import Path
from fractions import Fraction as F
from coupled_1006_all_affine import assemble,dense,family,grams,solve
def main():
    p=argparse.ArgumentParser();p.add_argument("--output",type=Path,required=True);a=p.parse_args()
    old=family();g=grams();out=[]
    for label,G in g.items():
        ng=len(G);types=[(label,2,ng)]
        for mode in ("all","obstruct_scale","one_homogeneous","none"):
            cols=[]
            for j in range(ng):
                keep=[0,1,2] if j or mode=="all" else ({"obstruct_scale":[1,2],"one_homogeneous":[0,2],"none":[]}[mode])
                B=[[str(row[k]) for k in keep] for row in old]
                # Every ghost contraction has one free scalar parameter,
                # and a distinct particular scalar dependence on its old basis.
                cols.append(({"label":label,"column":j},{"terminal":list(map(int,label)),
                    "status":"complete_contracted_ghost_column_bridge","scalar_coordinates":2,
                    "ghost_column":j,"complete_ghost_columns":ng,
                    "homogeneous_dimension":1,"old_rank":len(keep),"factor_rank":1,
                    "homogeneous_contracted_columns":[["1"],["0"]],
                    "old_particular_contracted_columns":[[str((j+1)*(k+1)) for k in keep],[str((j+2)*(k+3)) for k in keep]],
                    "old_admissible_basis":B}))
            rows,R,n,layout,seen=assemble(types,[],cols,old,{label:G})
            sol=solve(dense(rows,n),dense(R,3),min(n,len(rows)))
            expected={"all":0,"obstruct_scale":1,"one_homogeneous":1,"none":3}[mode]
            assert sol["exact_old_constraint_rank"]==expected
            assert sol["prescribed_nonzero_scale_possible"]==(mode in ("all","one_homogeneous"))
            assert sol["homogeneous_new_coordinate_dimension"]==ng
            assert sol["rank"]==n-ng
            out.append({"label":label,"mode":mode,"complete_ghost_columns":ng,"old_constraint_rank":expected,
                "fixed_old_dimension":ng,"original_row_checks":sol["original_equation_residual_checks"],
                "homogeneous_row_checks":sol["exact_homogeneous_row_checks"]})
    assert len(out)==32
    a.output.write_text(json.dumps({"passed":True,"controls":out,"score_credit":0},indent=2)+"\n")
    print("MULTICOPY_AFFINE_CONTROLS",len(out),sum(x["original_row_checks"] for x in out),sum(x["homogeneous_row_checks"] for x in out),flush=True)
if __name__=="__main__":main()
