"""Independent exact replay of the full factored scalar operator.

Every marked colour/exterior-pair factor is checked, including every
zero coordinate. The original ghost factor archive is independently
authenticated by load(). No product row is discarded: its coefficients
are recovered by the exact contraction over the complete adjoint
multiplicity. This representation does not solve the transfer equations.
"""
import argparse
from pathlib import Path
import gzip
import json
from time import monotonic_ns
from flint import fmpq, fmpq_mat
from global_raw_coupled_review import load, digest, CompactReview, general_mark, mask_word, rational

def run(args):
    start=monotonic_ns()
    inputs,routes,by_input=load(args)
    review=CompactReview(args.extra)
    width_total=rows=coefficients=nonzero=blocks=virtual_rows=virtual_coefficients=0
    active=ghost_total=variables=route_total=couplings=0
    with gzip.open(args.matrix,"rt") as f:
        assert f.readline().split()==["F4_FACTORED_V1","190"]
        for label,(ng,ns) in sorted(inputs.items()):
            rs=routes.get(label,{})
            line=f.readline().split()
            assert line[0]=="I" and list(map(int,line[1:8]))==[*label,ng,ns,len(rs)]
            width,nplans=map(int,line[8:])
            plans=[]; offset=0
            if ng:
                active+=1; ghost_total+=ng; variables+=ng*ns
                for i,(spectator,copies) in enumerate(review.types):
                    seeds,dim,_=review.seeds(label,spectator)
                    if not dim:continue
                    assert f.readline().split()==["P",str(i),str(copies),str(offset),str(dim)]
                    plans.append((i,spectator,copies,seeds,dim))
                    offset+=copies*dim
                assert offset==by_input[label]["complete_coupled_highest_columns"]
            assert width==offset and nplans==len(plans)
            width_total+=width
            for mu,(nc,ghost) in sorted(rs.items()):
                route_total+=1;couplings+=nc
                assert f.readline().split()==["R",*map(str,mu),str(nc),str(len(ghost))]
                for word in sorted(ghost):assert f.readline().split()==["G",str(word)]
                if not ghost:continue
                for i,spectator,copies,seeds,dim in plans:
                    line=f.readline().split()
                    assert line[:2]==["S",str(i)] and len(line)==3
                    count=int(line[2]); actual={}
                    for _ in range(count):
                        line=f.readline().split()
                        assert len(line)==2+nc*dim
                        mark,pair=map(int,line[:2])
                        assert 0<=mark<52 and pair.bit_count()==2 and pair>>52==0
                        key=mark,mask_word(pair)
                        row=tuple(fmpq(s) for s in line[2:])
                        assert key not in actual and any(row)
                        actual[key]=row
                        nonzero+=sum(bool(x) for x in row)
                    marked=general_mark(review,label,mu,seeds,spectator,nc)
                    expected={key:tuple(row) for key,row in marked.items() if any(row)}
                    assert actual==expected,(label,mu,spectator)
                    rows+=count;coefficients+=count*nc*dim;blocks+=1
                    # These count potential stored product rows, including cancellations.
                    virtual_rows+=count*len(ghost)
                    virtual_coefficients+=count*len(ghost)*dim*ng
            print(json.dumps(dict(input=label,width=width,checked_rows=rows,
                                  checked_coefficients=coefficients,virtual_rows=virtual_rows)),flush=True)
        assert not f.read().strip()
    assert (active,ghost_total,variables,width_total,route_total,couplings)==(97,182,30112,126002,1897,2029)
    receipt=dict(passed=True,scope="Complete independent exact native marked scalar factor replay; ghost factors authenticated separately",
        active=active,ghost_columns=ghost_total,original_variables=variables,raw_width=width_total,
        routes=route_total,couplings=couplings,independent_blocks=blocks,independent_rows=rows,
        independent_coefficients=coefficients,nonzero_factor_coefficients=nonzero,
        virtual_product_rows=virtual_rows,virtual_product_coefficients=virtual_coefficients,
        matrix_sha256=digest(args.matrix),ghost_sha256=digest(args.ghost),rows_sha256=digest(args.rows),
        source_sha256=digest(Path(__file__)),elapsed_nanoseconds=monotonic_ns()-start,score_credit=0)
    args.output.write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("ghost","rows","extra","matrix","output"):
        p.add_argument("--"+name,required=True,type=Path)
    run(p.parse_args())

if __name__=="__main__":main()
