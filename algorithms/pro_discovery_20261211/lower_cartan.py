"""Exact Cartan-image certificates for every proper negative cycle factor.

The entire native source is spanned before solving its full outgoing map.
This tests the Cartan image of all cycles, including finite-colour relations,
without assuming that Cartan-invisible cohomology vanishes.
"""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import resource
import sys
import time

from flint import fmpq_mat, nmod_mat

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/"algorithms/su_full_jet_census_20261206"))
import native_pure
from native_pure import Diagonal
from native_coefficients import pivots
from highest_frame import build, encode_rows
from search_cycle import NativeCoefficients
from symmetry_kernel import complete_kernel,character_pair


def factorisation(actions,cartans,height):
    """Certify all cycle images using exact dependencies of complete columns."""
    modular=nmod_mat([[int(action.get(row,0))%1000003 for action in actions]
                     for row in range(height)],1000003)
    selected=pivots(modular)
    if selected:
        minor_columns=nmod_mat([[modular[i,j] for j in selected] for i in range(height)],1000003)
        rows=pivots(minor_columns.transpose())
    else:
        rows=[]
    matrix=fmpq_mat([[actions[j].get(i,0) for j in selected] for i in rows])
    independent=set(selected)
    free=[j for j in range(len(actions)) if j not in independent]
    right=fmpq_mat([[actions[j].get(i,0) for j in free] for i in rows])
    coefficients=matrix.solve(right) if rows else fmpq_mat(0,len(free))
    cycle_values=[]
    for column,j in enumerate(free):
        residual=Counter(actions[j])
        cartan=Counter(cartans[j])
        for k,other in enumerate(selected):
            coefficient=coefficients[k,column]
            if coefficient:
                for key,value in actions[other].items():
                    residual[key]-=coefficient*value
                for key,value in cartans[other].items():
                    cartan[key]-=coefficient*value
        if any(residual.values()):
            raise ArithmeticError("The modular rank is not the exact complete outgoing rank")
        cycle_values.append({key:value for key,value in cartan.items() if value})
    return dict(selected_columns=selected,selected_rows=rows,free_columns=free,
                exact_dependency_coefficients=[[str(coefficients[i,j]) for j in range(len(free))]
                                               for i in range(len(rows))],
                outgoing_rank=len(selected),complete_cycle_kernel_dimension=len(free),
                all_cycle_Cartan_values_zero=not any(cycle_values),
                cycle_Cartan_values=[[[key,str(value)] for key,value in sorted(row.items())]
                                    for row in cycle_values])


def block(repository,colours,shape,length,out,stable_theorem=None):
    began,cpu=time.monotonic_ns(),time.process_time_ns()
    output=Path(out);output.mkdir(parents=True,exist_ok=True)
    source=character_pair(repository,0,shape,length)[0]
    finite=character_pair(repository,colours,shape,length)[0]
    target_stable=character_pair(repository,0,shape,length+1)[0]
    target_finite=character_pair(repository,colours,shape,length+1)[0]
    record=dict(schema="complete-lower-cycle-Cartan-image-v1",colours=colours,
                shape=shape,length=length,parity=-1,
                stable_source_dimension=source,finite_source_dimension=finite,
                stable_target_dimension=target_stable,finite_target_dimension=target_finite)
    if not finite:
        record.update(method="zero complete finite character",all_cycle_Cartan_values_zero=True)
    elif stable_theorem is not None and target_stable==target_finite:
        record.update(method="injective complete target specialization and the frozen stable theorem",
                      stable_theorem_sha256=sha256(stable_theorem.read_bytes()).hexdigest(),
                      all_cycle_Cartan_values_zero=True)
    else:
        su=native_pure
        basis,kernel=complete_kernel(repository,su,shape,length)
        diagonal=Diagonal(colours,(*shape,0,0,0))
        cartans=[diagonal.expression(expression) for expression in basis]
        record.update(source_symmetry_kernel=kernel,complete_source_basis=encode_rows(basis),
                      source_Cartan_values=[[[key,str(value)] for key,value in sorted(row.items())]
                                           for row in cartans])
        if not any(cartans):
            record.update(method="zero Cartan polynomial on every native source basis vector",
                          all_cycle_Cartan_values_zero=True)
        else:
            target_path=output/"target-frame.json"
            target=build(repository,colours,shape,length+1,target_path)
            coordinate=NativeCoefficients(target)
            actions=[coordinate.evaluate(su.differential(expression)) for expression in basis]
            proof=factorisation(actions,cartans,target_finite)
            record.update(method="exact kernel of the complete outgoing coefficient map",
                          target_frame_sha256=sha256(target_path.read_bytes()).hexdigest(),
                          complete_outgoing_columns=[[[key,str(value)] for key,value in sorted(row.items())]
                                                     for row in actions],**proof)
    record.update(wall_ns=time.monotonic_ns()-began,processor_ns=time.process_time_ns()-cpu,
                  peak_process_RSS_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    (output/"certificate.json").write_text(json.dumps(record,separators=(",",":"))+"\n")
    return record


def lower_blocks(colours,shape,length):
    """Every irreducible that can contain a proper factor's ordinary charge."""
    maximum_degree=sum(shape)-2
    for degree in range(2,maximum_degree+1):
        for second in range(degree//2,-1,-1):
            first=degree-second
            # A representation (first,second) contains the ordinary weight
            # (u,degree-u) precisely for second <= u <= first.
            possible=any(second<=u<=first and 0<=u<=shape[0] and 0<=degree-u<=shape[1]
                         for u in range(degree+1))
            if not possible:
                continue
            for size in range(3,min(length-2,degree)+1,2):
                minimum=size+max(0,size-2*(colours-1))
                if minimum<=degree:
                    yield (first,second),size


def all_blocks(repository,colours,shape,length,out,stable_theorem=None):
    output=Path(out);output.mkdir(parents=True,exist_ok=True)
    rows=[]
    for (first,second),size in lower_blocks(colours,shape,length):
        name=f"degree-{first+second}-shape-{first}-{second}-length-{size}"
        record=block(repository,colours,(first,second),size,output/name,stable_theorem)
        rows.append(dict(shape=[first,second],length=size,path=name+"/certificate.json",
                         sha256=sha256((output/name/"certificate.json").read_bytes()).hexdigest(),
                         all_cycle_Cartan_values_zero=record["all_cycle_Cartan_values_zero"]))
        print(json.dumps(dict(stage="all proper negative cycle factors",completed=len(rows),
                              block=name,zero=rows[-1]["all_cycle_Cartan_values_zero"])),flush=True)
    receipt=dict(schema="complete-proper-products-Cartan-annihilation-v1",colours=colours,
                 target_shape=shape,target_length=length,blocks=rows,
                 all_proper_product_Cartan_values_zero=all(row["all_cycle_Cartan_values_zero"] for row in rows),
                 degree_one_invariants_zero="Every one-letter native trace is zero by tracelessness.",
                 parity_coverage="On Cartan-valued odd jets conjugation is (-1)^length. Hence a nonzero odd-total-length product requires a negative-conjugation odd-length factor. Positive-conjugation odd-length factors have identically zero Cartan polynomial. All remaining factors have length and degree at least two.",
                 derivative_coverage="Every nonnegative pure dotted jet mode at every listed total degree and length belongs to the complete native highest weights. Rotation lowering supplies every ordinary weight of each complete representation.",
                 stable_multiplication="Stable negative pure-dotted cohomology is zero under the frozen stable theorem. Stable positive factors are included among the complete finite factor spaces.",
                 translations=dict(parent_degree=sum(shape)-1,
                    minimum_nonzero_Cartan_degree=length+max(0,length-2*(colours-1)),
                    complete_parent_Cartan_space_zero=length+max(0,length-2*(colours-1))>sum(shape)-1))
    (output/"products.json").write_text(json.dumps(receipt,indent=2)+"\n")
    return receipt


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,default=ROOT)
    parser.add_argument("--colours",type=int,required=True)
    parser.add_argument("--shape",type=int,nargs=2,required=True)
    parser.add_argument("--length",type=int,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--stable-theorem",type=Path)
    parser.add_argument("--one-block",action="store_true")
    args=parser.parse_args()
    function=block if args.one_block else all_blocks
    function(args.repository,args.colours,tuple(args.shape),args.length,args.out,args.stable_theorem)
