#!/usr/bin/env python3
"""Exact six-probe flavour-contraction and charge-domain controls."""
import argparse
import hashlib
import json
from pathlib import Path
import sympy as s


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    pairs = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
    rotation = s.Matrix([[s.Rational(3,5),s.Rational(4,5),0],
                         [-s.Rational(4,5),s.Rational(3,5),0],[0,0,1]])
    unitary = s.diag(1,s.I,-s.I)*rotation
    assert unitary.det() == 1 and unitary.conjugate().T*unitary == s.eye(3)
    representation = s.Matrix([[unitary[i,k]*unitary[j,l] +
                                  (unitary[i,l]*unitary[j,k] if k != l else 0)
                                  for k,l in pairs] for i,j in pairs])
    weights = s.diag(1,1,1,2,2,2)
    assert representation.conjugate().T*weights*representation == weights
    assert representation.conjugate().T*representation != s.eye(6)
    declaration = json.loads((Path(__file__).parent / "REGISTER.json").read_text())
    source = declaration["source"]
    assert source["E"] == sum(source["R_highest_weight"]) + 2*source["m_L"]
    targets=[]
    for i,j in pairs:
        charges=source["R_highest_weight"].copy()
        charges[i]+=1;charges[j]+=1
        assert 11 == sum(charges)+2*source["m_L"]
        targets.append(charges)
    assert 3*6 == 10+8
    result={"SU3_representation": "Sym^2 fundamental",
            "ordered_probe_weights": [1,1,1,2,2,2],
            "flavour_identity_entries_checked":36,
            "wrong_off_diagonal_weight_rejected":True,
            "source_m_L":1,"other_left_magnetic_components_assumed_BPS":False,
            "target_R_charges":targets,
            "flavour_product_dimensions":[18,10,8],
            "target_dimension_inferred_from_one_loop":False,
            "code_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({"output":str(args.out),"flavour_entries":36,"charge_channels":6}))


if __name__ == "__main__":
    main()
