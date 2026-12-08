"""Reconstruct and decompose rational middle cochains in the original F4 bases."""
import argparse
from fractions import Fraction
import gzip
from math import lcm
from pathlib import Path

import numpy as np

from check_fibre import read_json
from homogeneous import indices
from incoming_matrix import HERE, FAMILIES, MIDDLE, matrix
from integral_solutions import FIRST_COMPONENT, RANKS, evaluate_rows, read_array
from integer_frame import FIRST, first_fields
from middle_product import coefficients, at_fields
from solve_fibre import save, solve_pivots, weighted_sum


DATA = HERE/"data/integral"


def display(value):
    if max(abs(value.numerator).bit_length(),value.denominator.bit_length()) < 12000:
        return str(value)
    return {"numerator_hex":hex(value.numerator),"denominator_hex":hex(value.denominator)}


def fraction(value):
    if isinstance(value,dict):
        return Fraction(int(value["numerator_hex"],16),int(value["denominator_hex"],16))
    return Fraction(value)


def native_middle(k):
    if k == 0:
        pin=read_json(FIRST_COMPONENT/"pairings.json")["middle_frame_sha256"]
        return read_array(FIRST_COMPONENT/"middle.i64.gz",1851,1851,pin), np.arange(1851)
    meta=read_json(DATA/"middle.json")
    return read_array(DATA/"middle.i64.gz",1869,meta["all_sparse_columns"],meta["matrix_sha256"]),np.asarray(meta["selected_columns"])


def native_product(k):
    if k == 0:
        return [81*int(v) for v in read_json(FIRST_COMPONENT/"product.json")["product_coordinates"]]
    rule=(coefficients()[1],)
    width=read_json(DATA/"middle.json")["all_sparse_columns"]
    result=[]
    for j in range(width//52):
        result.extend(81*int(v) for v in at_fields(first_fields(FIRST+j),rule,True)[0])
    return result


def incoming(name,k,pins,second):
    n=pins[name]["rows"]
    if k==0 and "numerator_sha256" in pins[name]:
        return read_array(FIRST_COMPONENT/(name+".i64.gz"),n,1851,pins[name]["numerator_sha256"])
    if k==1 and name not in ("433-sym","442-alt"):
        return read_array(DATA/(name+".i64.gz"),n,second["columns"],second["families"][name]["sparse_numerator_sha256"])
    return None


def scalar_data():
    return read_json(FIRST_COMPONENT/"pairings.json")["families"],read_json(DATA/"transport-4332.json")


def reconstruct(boundary):
    if boundary is not None and not 0<=boundary<10007:
        raise ValueError("The boundary index must be an original predecessor")
    pins,second=scalar_data()
    result=[]
    for k in (0,1):
        mid,cols=native_middle(k)
        value=native_product(k)
        if boundary is not None:
            start=0
            for name in FAMILIES:
                stop=start+pins[name]["rows"]
                if start<=boundary<stop:
                    a=incoming(name,k,pins,second)
                    if a is not None:
                        value=[v+int(x) for v,x in zip(value,a[boundary-start],strict=True)]
                    break
                start=stop
        x=solve_pivots(mid[:,cols],[value[i] for i in cols],1)
        den=lcm(*(v.denominator for v in x))
        residual=weighted_sum([int(den*v) for v in x],mid)
        if residual!=[den*v for v in value]:
            raise ArithmeticError("The reconstructed target failed the full native frame")
        result.extend(x)
    if result[1850] != Fraction(243,2):
        raise ArithmeticError("The original product class changed")
    return {"original_middle_coordinates":[display(x) for x in result],
            "added_original_predecessor":boundary,"nonzero_coordinates":sum(x!=0 for x in result),
            "rational_evaluation_checks":[1851,2236]}


def decompose(values,folder):
    if len(values)!=3720:
        raise ValueError("Supply the 3720 original native cochain coefficients in basis order")
    sample=read_json(MIDDLE/"middle-action.json.gz")
    evaluations=sample["4431"]+sample["4332"]
    outgoing=sum((x*Fraction(row[1]) for x,row in zip(values,evaluations,strict=True)),Fraction())
    if outgoing:
        return {"closed":False,"boundary":False,"original_Q0_evaluation":display(outgoing),
                "evaluation_seed":read_json(MIDDLE/"middle-independent.json")["seed"]}
    frame=read_json(folder/"frame.json")
    chosen,_,_=indices(read_json(RANKS))
    product_coefficient=Fraction(2,243)*values[1850]
    den=lcm(product_coefficient.denominator,*(v.denominator for v in values))
    product_num=int(den*product_coefficient)
    targets=[]
    for k,native in enumerate((values[:1851],values[1851:])):
        middle,_=native_middle(k)
        part=weighted_sum([int(den*v) for v in native],middle)
        if product_num:
            part=[y-product_num*x for y,x in zip(part,native_product(k),strict=True)]
        targets.append(part)
    reduced=[targets[0][j] for j in frame["first_indices"]]+[targets[1][j] for j in frame["second_point_colour_indices"]]
    pivots=evaluate_rows(chosen,folder,frame)
    if int(matrix(pivots%1009).det())!=frame["minor_mod_1009"] or not frame["minor_mod_1009"]:
        raise ArithmeticError("The primitive minor changed")
    x=solve_pivots(pivots,reduced,den)
    div=lcm(*(v.denominator for v in x))
    vector=[0]*10007
    for i,v in zip(chosen,x,strict=True):
        vector[i]=int(div*v)
    pins,second=scalar_data()
    discrepancy=[[div*v for v in target] for target in targets]
    start=0
    for name in FAMILIES:
        stop=start+pins[name]["rows"]
        weights=vector[start:stop]
        if any(weights):
            for k in (0,1):
                block=incoming(name,k,pins,second)
                if block is not None:
                    delta=weighted_sum(weights,block)
                    discrepancy[k]=[v-den*w for v,w in zip(discrepancy[k],delta,strict=True)]
        start=stop
    mismatch=next(((k,i,display(Fraction(v,den*div))) for k,part in enumerate(discrepancy)
                   for i,v in enumerate(part) if v),None)
    if mismatch is not None:
        return {"closed":False, "boundary":False, "nonzero_remainder":mismatch}
    return {"closed":True,"boundary":product_num==0,
            "product_coefficient":display(product_coefficient),
            "zero_evaluations":[sum(v==0 for v in row) for row in discrepancy],
            "nonzero_remainder":mismatch,
            "pivot_predecessor_coordinates":[[int(i),display(v)] for i,v in zip(chosen,x,strict=True) if v],
            "free_predecessor_coordinates":6991}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="task",required=True)
    a=sub.add_parser("product")
    a.add_argument("--plus-boundary",type=int)
    b=sub.add_parser("decompose")
    b.add_argument("--frame",type=Path,required=True)
    group=b.add_mutually_exclusive_group(required=True)
    group.add_argument("--middle",type=Path)
    group.add_argument("--native-row",type=int,choices=range(3720),metavar="0..3719")
    for cmd in (a,b):
        cmd.add_argument("--out",type=Path,required=True,help="gzip-compressed JSON")
    args=p.parse_args()
    if args.task=="product":
        record=reconstruct(args.plus_boundary)
    else:
        if args.middle:
            vector=[fraction(v) for v in read_json(args.middle)["original_middle_coordinates"]]
        else:
            vector=[Fraction(i==args.native_row) for i in range(3720)]
        record=decompose(vector,args.frame)
    save(args.out,record)
    print({k:v for k,v in record.items() if k not in ("original_middle_coordinates","pivot_predecessor_coordinates")},flush=True)
