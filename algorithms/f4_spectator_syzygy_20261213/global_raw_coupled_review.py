"""Prepare and independently review the complete raw coupled scalar map.

The ghost factors and their original-row identities are authenticated,
not recalculated. The raw highest-coordinate presentation retains all
126002 active scalar seed/copy coordinates before the remaining transfer
equations. Neither this producer nor the reviewer solves the transfer
kernel or changes the 30112 final native coordinate labels.
"""
import argparse
from collections import defaultdict
from fractions import Fraction
from functools import cache
import gzip
import json
from pathlib import Path
import sys
from hashlib import sha256
from time import monotonic_ns

from GLOBAL_GHOST_ROW_CERTIFICATE import read_all
from flint import fmpq, fmpq_mat
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/"f4_matter_extension_20261213"
sys.path.insert(0,str(OLD))
from ten_type_compact_review import CompactReview,add,rational
from scalar_pilot_review import mask_word

def digest(path):
    h=sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""):h.update(block)
    return h.hexdigest()

def load(args):
    assert digest(args.ghost)=="4934a9dac4d5b268c2bc7ffe28e727c5d8036ed5b0d81612dd0f417519690dac"
    assert digest(args.rows)=="b1a1c1c983eb6beb17d59a4ef3a1ad40127ff00b2b1ec23cea659c4d8668f385"
    inputs,outputs=read_all(args.ghost)
    planpath=OLD/"review_global_plan.json"
    assert digest(planpath)=="ca3da013370ddbd26dc4a7bae90113c39a42ec12bbb5f76a1e9d52469011488a"
    plan=json.loads(planpath.read_text())
    by_output={tuple(x["weight"]):x for x in plan["output_checks"]}
    by_input={tuple(x["weight"]):x for x in plan["input_checks"]}
    with gzip.open(args.rows,"rt") as stream:
        cert={tuple(x["output_weight"]):x for x in map(json.loads,stream)}
    assert set(cert)==set(outputs)==set(by_output) and len(cert)==190
    routes=defaultdict(dict)
    full=selected=0
    for mu,entries in outputs.items():
        saved=cert[mu];p=by_output[mu]
        assert saved["literal_rows"]==p["complete_exterior_four_weight_space"]
        assert saved["scalar_factor_columns"]==p["scalar_factor_columns"]
        words=saved["selected_words"]
        assert len(words)==saved["native_rank"] and len(set(words))==len(words)
        assert set(words)<=set(saved["all_literal_words"])
        full+=saved["literal_rows"]*p["complete_spectator_coordinate_capacity"]
        selected+=len(words)*p["complete_spectator_coordinate_capacity"]
        for label,nc,ng,rows in entries:
            assert ng==inputs[label][0] and mu not in routes[label]
            routes[label][mu]=(nc,{word:rows[word] for word in words if word in rows})
    assert sum(len(x) for x in routes.values())==1897
    assert sum(nc for rs in routes.values() for nc,rows in rs.values())==2029
    assert full==1280645878 and selected==3364063
    return inputs,routes,by_input

def prepare(args,inputs,routes):
    with args.output.open("w") as f:
        print(len(inputs),file=f)
        for label,(ng,ns) in sorted(inputs.items()):
            rs=routes.get(label,{})
            print(*label,ng,ns,len(rs),file=f)
            for mu,(nc,rows) in sorted(rs.items()):
                print(*mu,nc,len(rows),file=f)
                for word,row in sorted(rows.items()):print(word,*row,file=f)
    print(json.dumps(dict(passed=True,inputs=190,selected_rows=125,selected_capacity=3364063,
                          selected_input_sha256=digest(args.output))),flush=True)

def general_mark(review,highest,mu,seeds,spectator,nc):
    native=review.native
    colours,kernel=native.adjoint_seeds(highest,mu)
    assert colours and len(kernel[0])==nc
    dim=len(next(iter(seeds.values())))
    tops=dict(zip(colours,kernel))
    @cache
    def descendant(colour):
        if colour in tops:
            z=tops[colour]
            return {word:[rational(a)*b for a in z for b in row]
                    for word,row in seeds.items() if any(z)}
        weight=tuple(a-b for a,b in zip(mu,native.labels((colour,))))
        divisor=native.casimir(highest)-native.casimir(weight)
        if divisor<=0:return {}
        result={}
        for raising in native.positive:
            lowering=native.opposite[raising]
            for prev in range(52):
                coeff=native.brackets[raising][prev].get(colour,0)
                if not coeff:continue
                scale=-2*native.inverse[raising,lowering]*coeff/divisor
                for word,row in native.act_word(lowering,descendant(prev)).items():
                    add(result,word,row,scale)
        return result
    marked={}
    for colour in range(52):
        for word,row in descendant(colour).items():
            for pos,a in enumerate(word):
                for b,coeff in native.brackets[colour][a].items():
                    add(marked,(b,word[:pos]+word[pos+1:]),row,(-1)**pos*coeff)
    descendant.cache_clear()
    for (mark,word),row in marked.items():
        assert len(row)==nc*dim
        assert native.labels((mark,)+word)==tuple(a-b for a,b in zip(mu,spectator))
    return marked

def review_all(args,inputs,routes,by_input):
    start=monotonic_ns()
    review=CompactReview(args.extra)
    checked=0;coefs=0;blocks=0;all_width=0;total_rows=0;total_nonzero=0
    with gzip.open(args.matrix,"rt") as f:
        assert int(f.readline())==190
        for label,(ng,ns) in sorted(inputs.items()):
            rs=routes.get(label,{})
            line=f.readline().split()
            assert line[0]=="I" and list(map(int,line[1:8]))==[*label,ng,ns,len(rs)]
            width,nplans=map(int,line[8:])
            plans=[];offset=0
            if ng:
                for i,(spectator,copies) in enumerate(review.types):
                    seeds,dim,_=review.seeds(label,spectator)
                    if not dim:continue
                    assert f.readline().split()==["P",str(i),str(copies),str(offset),str(dim)]
                    plans.append((i,spectator,copies,seeds,dim))
                    offset+=copies*dim
                assert offset==by_input[label]["complete_coupled_highest_columns"]
            assert width==offset and nplans==len(plans)
            all_width+=width
            verify=args.control is None or label==tuple(args.control)
            for mu,(nc,ghost) in sorted(rs.items()):
                line=f.readline().split()
                assert line==["R",*map(str,mu),str(nc),str(len(ghost))]
                for word in sorted(ghost):
                    assert f.readline().split()==["G",str(word)]
                if not ghost:continue
                for i,spectator,copies,seeds,dim in plans:
                    line=f.readline().split()
                    assert line[:2]==["S",str(i)] and len(line)==3
                    count=int(line[2]);actual={}
                    for _ in range(count):
                        line=f.readline().split()
                        assert len(line)==3+dim*ng
                        mark,pair,word=map(int,line[:3])
                        row=tuple(fmpq(s) for s in line[3:])
                        assert 0<=mark<52 and pair.bit_count()==2 and pair>>52==0
                        assert word in ghost and any(row)
                        key=(mark,mask_word(pair),word)
                        assert key not in actual
                        actual[key]=row
                        total_nonzero+=sum(bool(x) for x in row)
                    total_rows+=count
                    if not verify:continue
                    marked=general_mark(review,label,mu,seeds,spectator,nc)
                    expected={}
                    # Independent matrix multiplication, not the producer's
                    # scalar-index loop. Every zero entry is also checked.
                    ghost_matrices={word:fmpq_mat([[rational(row[c*ng+j]) for j in range(ng)]
                                              for c in range(nc)]) for word,row in ghost.items()}
                    for (mark,pair),row in marked.items():
                        A=fmpq_mat([[row[c*dim+h] for c in range(nc)] for h in range(dim)])
                        for word,G in ghost_matrices.items():
                            product=A*G
                            v=tuple(product[h,j] for h in range(dim) for j in range(ng))
                            if any(v):expected[mark,pair,word]=v
                    assert actual==expected,(label,mu,spectator)
                    checked+=len(expected)
                    coefs+=len(expected)*dim*ng
                    blocks+=1
            print(json.dumps(dict(input=label,width=width,verified=verify,
                                  cumulative_rows=total_rows,checked_rows=checked)),flush=True)
        assert not f.read().strip() and all_width==126002
    assert blocks and checked
    receipt=dict(passed=True,scope="All raw blocks parsed; exact independent coefficient comparison "
        +("on all active input types." if args.control is None else "on registered control input only."),
        control=args.control,active_raw_width=all_width,all_literal_factor_rows=total_rows,
        all_nonzero_coefficients=total_nonzero,independent_blocks=blocks,independent_rows=checked,
        independent_coefficients=coefs,matrix_sha256=digest(args.matrix),
        source_sha256=digest(Path(__file__)),elapsed_nanoseconds=monotonic_ns()-start,score_credit=0)
    args.output.write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("prepare","review"))
    p.add_argument("--ghost",required=True,type=Path)
    p.add_argument("--rows",required=True,type=Path)
    p.add_argument("--output",required=True,type=Path)
    p.add_argument("--extra",type=Path)
    p.add_argument("--matrix",type=Path)
    p.add_argument("--control",nargs=4,type=int)
    args=p.parse_args()
    inputs,routes,by_input=load(args)
    if args.mode=="prepare":prepare(args,inputs,routes)
    else:review_all(args,inputs,routes,by_input)

if __name__=="__main__":main()
