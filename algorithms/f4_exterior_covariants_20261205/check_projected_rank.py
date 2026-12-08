"""Test the two projected image ranks directly from covectors in the native middle basis."""
import argparse
from fractions import Fraction
import gzip
import json
from math import lcm
from pathlib import Path

from flint import fmpz_mat
import numpy as np

from incoming_matrix import FAMILIES, HERE, matrix
from integral_solutions import FIRST_COMPONENT, read_array
from integer_frame import first_fields, FIRST
from middle_product import at_fields, coefficients


DATA = HERE / "data/integral"


def read(path):
    raw=path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def run(k):
    shape = ("4431","4332")[k]
    evidence=read(DATA/f"projection-{shape}.json.gz")
    first=read(FIRST_COMPONENT/"pairings.json")
    second=read(DATA/"transport-4332.json")
    n=evidence["dimension"]
    if k == 0:
        select=np.arange(n)
        middle=read_array(FIRST_COMPONENT/"middle.i64.gz",n,n,first["middle_frame_sha256"])
        product=read(FIRST_COMPONENT/"product.json")["product_coordinates"]
    else:
        metadata=read(DATA/"middle.json")
        select=np.asarray(metadata["selected_columns"])
        middle=read_array(DATA/"middle.i64.gz",n,second["columns"],metadata["matrix_sha256"])[:,select]
        rule=(coefficients()[1],)
        vals=[]
        for j in range(second["columns"]//52):
            vals.extend(at_fields(first_fields(FIRST+j),rule,True)[0])
        product=[int(vals[j]) for j in select]
    if len(select) != n or len(set(select)) != n:
        raise ValueError("Incomplete native middle column set")
    middle_minor=int(matrix(middle % 1009).det())
    if not middle_minor:
        raise ArithmeticError("The exact middle frame is singular")
    # Prescribe the published values on the middle basis, then solve for evaluation weights.
    D=[[Fraction(v) for v in row] for row in evidence["native_cokernel_values"]]
    m=n-evidence["rank"]
    base=evidence["basis_rows"]
    if len(D) != n or any(len(row) != m for row in D) or len(base)!=m:
        raise ValueError("Invalid sizes for the separating covectors")
    if any(D[i][t] != (j==t) for j,i in enumerate(base) for t in range(m)):
        raise ArithmeticError("The separating covectors are dependent")
    den=lcm(*(x.denominator for row in D for x in row))
    rhs=fmpz_mat([[int(v*den) for v in row] for row in D])
    print(shape,"solving the original middle frame",flush=True)
    exact=fmpz_mat(middle.tolist())
    weights,divisor=exact.solve(rhs).numer_denom()
    if exact*weights != divisor*rhs:
        raise ArithmeticError("The weights do not implement the native covectors")
    applied=fmpz_mat([[81*int(x) for x in product]])*weights
    evaluated=[str(Fraction(int(x),int(divisor)*den)) for x in applied.entries()]
    if evaluated != evidence["product_values"]:
        raise ArithmeticError("The original closed product failed the projected tests")
    lower=np.empty((n-m,n-m),dtype=np.uint16)
    chosen=evidence["selected_rows"]
    cols=evidence["pivot_columns"]
    if (len(chosen)!=n-m or len(set(chosen))!=n-m or len(cols)!=n-m or len(set(cols))!=n-m
            or min(chosen)<0 or max(chosen)>=10007 or min(cols)<0 or max(cols)>=n):
        raise ValueError("Invalid selected native minor")
    start=0
    for family in FAMILIES:
        info=first["families"][family]
        count=info["rows"]
        local=[(j,i-start) for j,i in enumerate(chosen) if start<=i<start+count]
        active="numerator_sha256" in info if k==0 else family not in ("433-sym","442-alt")
        if active:
            if k==0:
                a=read_array(FIRST_COMPONENT/(family+".i64.gz"),count,n,info["numerator_sha256"])
            else:
                pin=second["families"][family]["sparse_numerator_sha256"]
                a=read_array(DATA/(family+".i64.gz"),count,second["columns"],pin)[:,select]
            for first_row in range(0,count,64):
                if any((fmpz_mat(a[first_row:first_row+64].tolist())*weights).entries()):
                    raise ArithmeticError(("Nonzero rational evaluation on a predecessor",family,first_row))
            if local:
                j,i=zip(*local)
                lower[list(j)]=a[np.ix_(i,cols)]%1009
        elif local:
            raise ArithmeticError("A zero projected family supplied a minor row")
        start+=count
    minor=int(matrix(lower).det())
    if start != 10007 or minor!=evidence["rank_minor"] or not minor:
        raise ArithmeticError("The projected lower rank failed")
    return {"shape":shape,"native_middle_minor_mod_1009":middle_minor,"native_predecessors":start,
            "rational_rank":n-m,"minor_mod_1009":minor,"independent_cokernel_covectors":m,
            "zero_pairings":m*start,"product_values":evaluated}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--component",type=int,choices=(0,1),required=True)
    p.add_argument("--write",type=Path)
    a=p.parse_args()
    report=run(a.component)
    out=json.dumps(report,indent=2)+"\n"
    if a.write:
        a.write.write_text(out)
    print(out,end="")
