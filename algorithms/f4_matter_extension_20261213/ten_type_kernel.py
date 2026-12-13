"""Exact rational kernel of the complete native transfer pivot rows."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import lcm
from pathlib import Path
import resource
from time import monotonic_ns,process_time_ns
from flint import fmpq_mat


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    args=parser.parse_args();start=monotonic_ns();cpu=process_time_ns()
    path=args.directory/"selected.txt"
    with path.open() as stream:
        columns,expected_rank,expected_kernel=map(int,stream.readline().split())
        rows=[];labels=[]
        for line in stream:
            fields=line.split();assert len(fields)==3+columns
            labels.append(list(map(int,fields[:3])));rows.append(fields[3:])
    assert len(rows)==expected_rank and columns-expected_rank==expected_kernel
    matrix=fmpq_mat(rows);reduced,rank=matrix.rref();assert rank==expected_rank
    pivots=[next(j for j in range(columns) if reduced[i,j]) for i in range(rank)]
    free=[j for j in range(columns) if j not in set(pivots)]
    assert len(free)==expected_kernel
    kernel=[[0]*expected_kernel for _ in range(columns)]
    scales=[]
    for index,column in enumerate(free):
        values=[-Fraction(str(reduced[i,column])) for i in range(rank)]
        denominator=lcm(*(value.denominator for value in values))
        scales.append(denominator);kernel[column][index]=denominator
        for pivot,value in zip(pivots,values):kernel[pivot][index]=int(value*denominator)
    product=matrix*fmpq_mat(kernel)
    assert all(not product[i,j] for i in range(rank) for j in range(expected_kernel))
    target=args.directory/"kernel.txt"
    with target.open("w") as stream:
        print(columns,expected_kernel,file=stream)
        for row in kernel:print(*row,file=stream)
    receipt={"passed":True,"columns":columns,"rational_selected_rank":rank,
             "candidate_kernel_columns":expected_kernel,"free_coordinates":free,
             "positive_independence_minor":list(map(str,scales)),
             "selected_sha256":sha256(path.read_bytes()).hexdigest(),
             "kernel_sha256":sha256(target.read_bytes()).hexdigest(),
             "reviewer_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
             "elapsed_nanoseconds":monotonic_ns()-start,"cpu_nanoseconds":process_time_ns()-cpu,
             "peak_resident_kib":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
             "scope":"Exact kernel of native pivot rows. Full transfer verification occurs on the reconstructed scalar tensors; this receipt alone does not complete the scalar basis.",
             "score_credit":0}
    (args.directory/"kernel-receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps({key:receipt[key] for key in ("passed","columns","rational_selected_rank","candidate_kernel_columns")}),flush=True)


if __name__=="__main__":main()
