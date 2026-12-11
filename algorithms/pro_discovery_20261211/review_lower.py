"""Independent exact verification of all proper-factor Cartan certificates."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import resource
import sys
import time

from flint import fmpq,nmod_mat

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/"algorithms/su_full_jet_census_20261206"))
from review_frame import action,character,evaluate,run as review_frame,word
from review_cartan import PureCartanCheck


def source_review(record):
    basis=[{word(trace):int(value) for trace,value in row} for row in record["complete_source_basis"]]
    n=record["colours"];shape=tuple(record["shape"]);length=record["length"]
    if len(basis)!=record["stable_source_dimension"]:
        raise ArithmeticError("The complete proper-factor source basis has the wrong size")
    words=sorted({key for expression in basis for key in expression})
    if nmod_mat([[expression.get(key,0) for key in words] for expression in basis],1000033).rank()!=len(basis):
        raise ArithmeticError("The complete proper-factor source basis is dependent")
    for expression in basis:
        if action(expression,"raise") or action(expression,"reverse")!={key:-value for key,value in expression.items()}:
            raise ArithmeticError("An independent full source symmetry equation failed")
        for key in expression:
            letters=[letter for trace in key for letter in trace]
            if len(letters)!=length or any(theta for _,_,theta in letters) or tuple(sum(letter[k] for letter in letters) for k in (0,1))!=shape:
                raise ArithmeticError("A proper-factor source left its complete native charge")
    diagonal=PureCartanCheck(n,shape)
    polynomials=[diagonal.polynomial(expression.items()) for expression in basis]
    expected=[{diagonal.monomial(key,(1+sum(shape)).bit_length(),length):fmpq(value) for key,value in row}
              for row in record["source_Cartan_values"]]
    if polynomials!=expected:
        raise ArithmeticError("An independent complete source Cartan polynomial differs")
    return basis,polynomials


def review_block(path,stable_theorem=None):
    record=json.loads(path.read_bytes())
    n=record["colours"];shape=tuple(record["shape"]);length=record["length"]
    if record["schema"]!="complete-lower-cycle-Cartan-image-v1" or record["parity"]!=-1:
        raise ValueError("Incorrect complete proper-factor certificate")
    expected=(character(0,shape,length),character(n,shape,length),
              character(0,shape,length+1),character(n,shape,length+1))
    names=("stable_source_dimension","finite_source_dimension","stable_target_dimension","finite_target_dimension")
    if expected!=tuple(record[key] for key in names):
        raise ArithmeticError("Independent complete proper-factor characters disagree")
    method=record["method"]
    if method=="zero complete finite character":
        if expected[1]:raise ArithmeticError("The finite proper-factor source is not zero")
    elif method=="injective complete target specialization and the frozen stable theorem":
        if stable_theorem is None or sha256(stable_theorem.read_bytes()).hexdigest()!=record["stable_theorem_sha256"] or expected[2]!=expected[3]:
            raise ArithmeticError("The full stable-target injectivity certificate failed")
    else:
        basis,cartans=source_review(record)
        if method=="zero Cartan polynomial on every native source basis vector":
            if any(cartans):raise ArithmeticError("The full native source has a nonzero Cartan polynomial")
        elif method=="exact kernel of the complete outgoing coefficient map":
            target_path=path.with_name("target-frame.json")
            if sha256(target_path.read_bytes()).hexdigest()!=record["target_frame_sha256"]:
                raise ValueError("The complete proper-factor target frame changed")
            review_frame(target_path)
            target=json.loads(target_path.read_bytes())
            if (target["colours"],tuple(target["shape"]),target["length"],target["parity"])!=(n,shape,length+1,-1):
                raise ValueError("The complete lower-factor target has a different native charge or group")
            derivatives=[action(expression,"differential") for expression in basis]
            if any(action(expression,"differential") for expression in derivatives):
                raise ArithmeticError("Independent full native nilpotence failed")
            matrix=evaluate(derivatives,target["coefficient_functionals"],n)
            actions=[{int(key):int(value) for key,value in row} for row in record["complete_outgoing_columns"]]
            if matrix!=[[action_column.get(row,0) for action_column in actions] for row in range(expected[3])]:
                raise ArithmeticError("An independent exact full outgoing coefficient differs")
            selected=record["selected_columns"];rows=record["selected_rows"];free=record["free_columns"]
            if len(set(selected))!=len(selected) or sorted(selected+free)!=list(range(len(basis))) or len(rows)!=len(selected):
                raise ValueError("The full native outgoing column partition is invalid")
            if rows and not nmod_mat([[matrix[i][j] for j in selected] for i in rows],1000033).det():
                raise ArithmeticError("The independent outgoing minor is singular")
            coefficients=[[fmpq(value) for value in row] for row in record["exact_dependency_coefficients"]]
            cycle_values=[]
            for k,j in enumerate(free):
                for row in range(len(matrix)):
                    if matrix[row][j]!=sum(matrix[row][other]*coefficients[i][k] for i,other in enumerate(selected)):
                        raise ArithmeticError("The complete exact outgoing relation failed")
                polynomial=Counter(cartans[j])
                for i,other in enumerate(selected):
                    coefficient=coefficients[i][k]
                    if coefficient:
                        for key,value in cartans[other].items():
                            polynomial[key]-=coefficient*value
                cycle_values.append({key:value for key,value in polynomial.items() if value})
            if any(cycle_values):
                raise ArithmeticError("A proper negative cycle factor has a nonzero Cartan image")
        else:
            raise ValueError("Unknown complete proper-factor proof method")
    if not record["all_cycle_Cartan_values_zero"]:
        raise ArithmeticError("The complete lower certificate did not establish zero Cartan cycle image")
    return dict(shape=shape,length=length,method=method,passed=True,sha256=sha256(path.read_bytes()).hexdigest())


def run(directory,stable_theorem=None):
    started,cpu=time.monotonic_ns(),time.process_time_ns()
    plan=json.loads((directory/"products.json").read_bytes())
    n=plan["colours"];first,second=plan["target_shape"];length=plan["target_length"]
    expected=[]
    for total in range(2,first+second-1):
        for b in range(total//2,-1,-1):
            a=total-b
            if max(b,total-second,0)>min(a,first,total):continue
            for size in range(3,min(length-2,total)+1,2):
                if size+max(0,size-2*(n-1))<=total:
                    expected.append(((a,b),size))
    actual=[(tuple(row["shape"]),row["length"]) for row in plan["blocks"]]
    if actual!=expected:
        raise ArithmeticError("The complete lower factor domain is missing or reorders a native block")
    rows=[]
    for item in plan["blocks"]:
        path=directory/item["path"]
        if sha256(path.read_bytes()).hexdigest()!=item["sha256"]:
            raise ValueError("A complete lower factor receipt changed")
        rows.append(review_block(path,stable_theorem))
        print(json.dumps(dict(stage="independent all-proper-factor review",completed=len(rows),block=item["path"])),flush=True)
    translation=length+max(0,length-2*(n-1))>first+second-1
    if not translation or not plan["all_proper_product_Cartan_values_zero"]:
        raise ArithmeticError("The full products or translation detector condition is incomplete")
    return dict(schema="independent-complete-proper-factor-review-v1",passed=True,
        products_sha256=sha256((directory/"products.json").read_bytes()).hexdigest(),blocks=rows,
        all_proper_product_Cartan_values_zero=True,complete_translation_parent_Cartan_space_zero=True,
        wall_ns=time.monotonic_ns()-started,processor_ns=time.process_time_ns()-cpu,
        peak_process_RSS_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory",type=Path,required=True)
    parser.add_argument("--stable-theorem",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    args.out.write_text(json.dumps(run(args.directory,args.stable_theorem),indent=2)+"\n")
