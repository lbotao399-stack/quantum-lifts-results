"""Exercise dependent equations, a conflicting source, disjoint pivots, and modular lifting."""
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from shared_targets import PRIME, build, recover, write


def local(root, target, pivot, other, rhs):
    folder = root/f"local-{target}"
    folder.mkdir(exist_ok=True)
    name = folder/f"{other:06}.json.gz"
    basis = f"control-{target}"
    write(name,{"basis":basis,"rows":[[other,3,[2]]]})
    write(folder/"result.json",{"order":1,"target":target,"classical_only":False,"rational_rank":1,
          "incident_source_directions":2,"pivot_variables":[pivot],"basis_sha256":basis,
          "relations_sha256":sha256(gzip.decompress(name.read_bytes())).hexdigest(),
          "particular_denominator":5,"particular_pivot_numerators":[rhs]})
    return folder


def run(root):
    folders = [local(root,0,0,1,7),local(root,1,0,1,7),local(root,2,2,3,-4)]
    joint = root/"joint"
    result = build(folders,joint)
    if (result["remaining_scalar_equations"],result["remaining_rational_rank"],result["joint_rational_rank"]) != (2,1,2):
        raise ArithmeticError("The dependent target equation acquired a pivot")
    for modulus in (None,PRIME,PRIME**2,PRIME**3):
        v = recover(folders,joint,{1:2,3:-1},modulus)
        for i,j,rhs in ((0,1,7),(2,3,-4)):
            residual = 15*v[i]+10*v[j]-3*rhs
            if (residual if modulus is None else residual % modulus):
                raise ArithmeticError("A control equation has nonzero residual")
    if recover(folders,joint,{1:2,3:-1}) != {0:Fraction(1,15),1:2,2:Fraction(-2,15),3:-1}:
        raise ArithmeticError("The exact solution differs from direct elimination")
    local(root,1,0,1,8)
    try:
        build(folders,joint)
    except ArithmeticError as error:
        if "outside the rational image" not in str(error):
            raise
    else:
        raise ArithmeticError("Inconsistent affine equations were accepted")
    return {"equations":3,"rank":2,"moduli_checked":[PRIME,PRIME**2,PRIME**3],"inconsistent_source_rejected":True}


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        print(json.dumps(run(Path(directory)),indent=2))
