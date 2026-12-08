"""Assemble the complete rational scalar action and decide its actual substituted vector."""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import gcd
from pathlib import Path

import numpy as np
from flint import fmpq, fmpq_mat, fmpz_mat, nmod_mat
from trace_bank import P
from trace_boundaries import independent

HERE=Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def write(path,value):
    path.write_bytes(gzip.compress(json.dumps(value,separators=(",",":")).encode(),mtime=0))


def assemble(basis, blocks, actual, outfile):
    raw=basis.read_bytes()
    source=json.loads(gzip.decompress(raw))
    values=load(actual)
    seeds=values["point_seeds"]
    rows,denominators=[],[]
    for path in blocks:
        data=load(path)
        if data["point_seeds"]!=seeds or any(len(r)!=len(seeds) for r in data["rows"]):
            raise ArithmeticError("Source and target point frames differ")
        rows.extend(data["rows"])
        denominators.extend([data.get("denominator",1)]*len(data["rows"]))
    if len(rows)!=len(source["recipes"]) or len(rows)!=999:
        raise ArithmeticError("Incomplete classical differential")
    wanted=[{0:1,3:27,4:81}[r["width"]] for r in source["recipes"]]
    if wanted!=denominators:
        raise ArithmeticError("The source denominators disagree with the native invariant tensors")
    packet={"basis_sha256":sha256(raw).hexdigest(),"shape":[4,3,3,3],"point_seeds":seeds,
            "row_denominators":denominators,"row_numerators":rows,
            "actual":values["rows"][values["shapes"].index([4,3,3,3])]}
    write(outfile,packet)


def primitive_integers(values):
    d=1
    for value in values:
        v=int(value.denominator)
        d=d*v//gcd(d,v)
    vector=[int(t*d) for t in values]
    divisor=gcd(*vector)
    if next(v for v in vector if v)<0:
        divisor=-divisor
    return [v//divisor for v in vector]


def solve(action_file,frame_file,extra_targets):
    a=load(action_file)
    frame=load(frame_file)
    if a["point_seeds"]!=frame["point_seeds"]:
        raise ArithmeticError("Different scalar frame")
    rows=a["row_numerators"]
    augmented=rows+[a["actual"]]
    residues=np.array([[int(v%P) for v in row] for row in augmented],dtype=np.int64)
    source_ids=independent(residues[:-1],P)
    rank=len(source_ids)
    selected=residues[source_ids]
    pivots=independent(selected.T,P)
    if len(pivots)!=rank:
        raise ArithmeticError("Non-square native differential minor")
    other=[j for j in range(residues.shape[1]) if j not in pivots]
    square=fmpq_mat([[rows[i][j] for j in pivots] for i in source_ids])
    rhs=fmpq_mat([[rows[i][j] for j in other] for i in source_ids])
    coefficients=square.solve(rhs,algorithm="dixon")
    relations=[]
    for k,j in enumerate(other):
        v=[fmpq(0)]*residues.shape[1]
        for m,b in enumerate(pivots):
            v[b]=-coefficients[m,k]
        v[j]=fmpq(1)
        relations.append(primitive_integers(v))
    for v in relations:
        if any(sum(c*t for c,t in zip(v,row)) for row in rows):
            raise ArithmeticError("Modular candidate rank differs from the rational evaluation rank")
    paired=[sum(c*t for c,t in zip(v,a["actual"])) for v in relations]
    tested=np.vstack((residues, np.array(frame["rows"],dtype=np.int64)))
    for path in extra_targets:
        extra=load(path)
        if extra["point_seeds"]!=a["point_seeds"]:
            raise ValueError("An extra target has different evaluation points")
        tested=np.vstack((tested,np.array(extra["rows"],dtype=np.int64)%P))
    test_ids=independent(tested,P)
    n=len(test_ids)
    if n>174:
        raise ArithmeticError("Native target character bound violated")
    test_cols=independent(tested[test_ids].T,P)
    det=int(nmod_mat(tested[test_ids][:,test_cols].tolist(),P).det())
    source_dens=[a["row_denominators"][i] for i in source_ids]
    native_minor=int(nmod_mat(selected[:,pivots].tolist(),P).det())
    for d in source_dens:
        native_minor=native_minor*pow(d,-1,P)%P
    witness=next((j for j,x in enumerate(paired) if x%P),next((j for j,x in enumerate(paired) if x),None))
    conclusion="nonexact" if witness is not None else ("exact" if n==174 else "undecided")
    result={"evaluated_source_dimension":999,"scalar_character_dimension":174,"evaluation_image_rank":rank,
            "native_image_minor":native_minor,"independent_source_rows":source_ids,"image_minor_columns":pivots,
            "evaluation_annihilators":relations,"actual_pairings":paired,"witness_index":witness,
            "actual_pairing_mod_1009":None if witness is None else paired[witness]%P,
            "target_frame_rank":n,"target_frame_rows":test_ids,"target_frame_columns":test_cols,
            "target_frame_determinant":det,"scalar_decision":conclusion}
    if n==174:
        result.update(rational_differential_rank=rank,source_kernel_dimension=999-rank,
                      scalar_cohomology_dimension=174-rank)
    if conclusion=="exact":
        target=fmpq_mat([[a["actual"][j]] for j in pivots])
        c=square.transpose().solve(target,algorithm="dixon")
        native=[c[j,0]*source_dens[j] for j in range(rank)]
        denoms=a["row_denominators"]
        for j,w in enumerate(a["actual"]):
            if sum(native[k]*fmpq(rows[i][j],denoms[i]) for k,i in enumerate(source_ids))!=w:
                raise ArithmeticError("Actual scalar primitive fails in the full target frame")
        result["primitive"]=[[i,int(q.numerator),int(q.denominator)] for i,q in zip(source_ids,native) if q]
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--basis",type=Path,default=HERE/"data/source-basis.json.gz")
    parser.add_argument("--action",type=Path,default=HERE/"data/action.json.gz")
    parser.add_argument("--frame",type=Path,default=HERE/"scalar-frame.json.gz")
    parser.add_argument("--block",type=Path,action="append",default=[])
    parser.add_argument("--actual",type=Path)
    parser.add_argument("--extra-target",type=Path,action="append",default=[])
    parser.add_argument("--write",type=Path)
    args=parser.parse_args()
    if args.block:
        assemble(args.basis,args.block,args.actual,args.action)
    answer=solve(args.action,args.frame,args.extra_target)
    if args.write:
        write(args.write,answer)
    else:
        if answer!=load(HERE/"data/decision.json.gz"):
            raise ArithmeticError("The saved degree-thirteen decision changed")
    print({k:answer[k] for k in ("evaluation_image_rank","native_image_minor","target_frame_rank",
                                  "actual_pairing_mod_1009","scalar_decision")})
