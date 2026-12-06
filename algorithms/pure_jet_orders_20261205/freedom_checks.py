"""Exercise a finite-only classical primitive and a nonexact freely chosen correction."""
import argparse
import json
from pathlib import Path

from trace_lift import add,frame,serialize,solve
from finite_primitives import finite_preimage,vanishes
from review_lift import check


def examples(repository,out):
    frame(repository)
    from su_trace_adapter_v1 import canonical_multi,conjugate,differential
    plus,minus=(1,0,()),(0,1,())
    sign,word=canonical_multi(((plus,minus),)*3)
    glueball={word:sign}
    primitive=finite_preimage(3,(3,3,0,0,0),glueball)
    relation=add(differential(primitive),glueball,-1)
    if not relation or not vanishes(3,relation) or vanishes(4,relation):
        raise ArithmeticError("The purported finite-only identity does not distinguish the ranks")
    phi=tuple((0,0,(i,)) for i in range(3))
    sign,word=canonical_multi(((plus,minus),(plus,minus),(phi[0],(0,0,(0,2))),
                               (phi[0],phi[1]),(phi[1],phi[1]),(phi[2],phi[2])))
    # The native epsilon orientation of psi^2 is minus the (1,3) Taylor letter.
    source={word:-sign}
    if differential(source) or conjugate(source)!=source:
        raise ArithmeticError("The chosen free coefficient is not a charge-even cycle")
    out.mkdir(parents=True,exist_ok=True)
    chain=solve(6,[2,2,3,3,3],source,{},out)
    checks=[check(out,6,[2,2,3,3,3],r) for r in range(5)]
    if not checks[1]["cancelled_trace_coordinates"]:
        raise ArithmeticError("The free correction did not change the following equation")
    report={"finite_threshold":{"colours":3,"power":3,"primitive":serialize(primitive),
             "stable_residual":serialize(relation),"residual_vanishes_at_three":True,
             "residual_vanishes_at_four":False},
            "six_colour_freedom":{"order_of_insertion":2,"leading":serialize(source),
             "trace_monomials_by_order":[s["trace_monomials"] for s in chain["corrections"]],
             "independent_residuals":checks}}
    (out/"controls.json").write_text(json.dumps(report,indent=2)+"\n")
    return report


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    results=examples(args.repository,args.out)
    print(results["six_colour_freedom"]["trace_monomials_by_order"])
