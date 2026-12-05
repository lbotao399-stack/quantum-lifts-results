"""Apply the coupled production map to an entire correction vector before evaluating the target profiles."""
import argparse
from collections import defaultdict
from fractions import Fraction
import gzip
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import pickle
import struct
import sys
from zipfile import ZipFile

import numpy as np


PRIME = 1000033
SOLUTION = "a3f3ea9e9448299610f5313c7a4271184b099850b7696989c5bf8f5ea5dd6f39"
KINDS = ("first","second_Q0","second_Q1")


def read(path):
    return json.loads(path.read_bytes())


def atom(path, raw):
    temporary=path.with_suffix(".writing")
    temporary.write_bytes(raw)
    temporary.replace(path)


def save(path, payload):
    atom(path,(json.dumps(payload,indent=2)+"\n").encode())


def encode(word, ids):
    return bytes(i for trace in word for i in (*(ids[x] for x in trace),0))


def decode(key, letters):
    if not key or key[-1] != 0:
        raise ValueError("Invalid encoded multitrace")
    return tuple(tuple(letters[i-1] for i in trace) for trace in key[:-1].split(b"\0"))


def combine(out, key, value):
    v=(out.get(key,0)+value)%PRIME
    if v:
        out[key]=v
    else:
        out.pop(key,None)


def write_expr(path, expr):
    data=bytearray()
    for word, value in sorted(expr.items()):
        data.extend(struct.pack("<BI",len(word),value))
        data.extend(word)
    raw=bytes(data)
    atom(path,gzip.compress(raw,compresslevel=3,mtime=0))
    return {"terms":len(expr),"sha256":sha256(raw).hexdigest()}


def read_expr(path, pin):
    raw=gzip.decompress(path.read_bytes())
    if sha256(raw).hexdigest()!=pin["sha256"]:
        raise ValueError("Sparse action checkpoint changed: "+path.name)
    offset=0
    for _ in range(pin["terms"]):
        n,c=struct.unpack_from("<BI",raw,offset)
        offset+=5
        word=raw[offset:offset+n]
        if len(word)!=n or not n or word[-1]!=0 or not 0<c<PRIME:
            raise ValueError("Invalid sparse action record")
        yield word,c
        offset+=n
    if offset!=len(raw):
        raise ValueError("Sparse action checkpoint has trailing data")


def setup(package):
    runtime=package/"runtime/work/sp3-native.nosync"
    sys.path.insert(0,str(runtime))
    import sp_environment
    import native_su_projection_v1 as projection
    import su_trace_adapter_v1 as algebra
    import su_quantum_integer_v1 as quantum
    from sp_full_profiles import profile
    first=read(runtime/"su3_correction_profiles_v1.json")
    second=read(runtime/"su3_second_correction_profiles_v1.json")
    quantum_plan=read(runtime/"su3_second_quantum_profiles_v1.json")
    return (first,second,quantum_plan),projection,algebra,quantum,profile


def load_vector(archive, supplied):
    if supplied:
        raw=supplied.read_bytes()
    else:
        with ZipFile(archive) as z:
            raw=z.read("second_solve_compact/particular.npy")
        if sha256(raw).hexdigest()!=SOLUTION:
            raise ValueError("Unexpected production correction vector")
    array=np.load(BytesIO(raw),allow_pickle=False)
    if array.shape!=(77639,) or array.dtype.kind not in "iu" or np.any(array<0) or np.any(array>=PRIME):
        raise ValueError("Expected all 77639 original residues in native order")
    return array,sha256(raw).hexdigest()


def by_profile(raw):
    return {tuple((tuple(k),n) for k,n in row["profile"]):row["index"] for row in raw["targets"]}


def source_folder(folder,kind,i):
    return folder/kind/f"{i:02}"


def prepare(package,archive,supplied,kind,folder,only):
    plans,pr,alg,quantum,profile=setup(package)
    plan=plans[KINDS.index(kind)]
    letters,ids,_=pr.alphabet(4)
    vector,vector_pin=load_vector(archive,supplied)
    source_manifest=read(package/"SOURCE_MANIFEST.json")
    target_ids=by_profile(plan)
    base=28311 if kind=="second_Q0" else 0
    for source in plan["sources"]:
        i,n=source["index"],source["dimension"]
        offset=base
        base+=n
        if only is not None and i not in only:
            continue
        seed_path=(package/"second_basis/shard0"/f"sources{i:02}" if kind=="second_Q0" else package/"first_basis"/f"profile{i:02}")/"independent_seeds.pkl"
        seed_raw=seed_path.read_bytes()
        seed_pin=sha256(seed_raw).hexdigest()
        if seed_pin!=source_manifest[seed_path.relative_to(package).as_posix()]:
            raise ValueError("Native seed list changed")
        dest=source_folder(folder,kind,i)
        dest.mkdir(parents=True,exist_ok=True)
        contract={"source":seed_pin,"vector":vector_pin,"kind":kind,"index":i,"offset":offset,"size":n,"prime":PRIME}
        receipt=dest/"result.json"
        if receipt.exists():
            if read(receipt)["inputs"]!=contract:
                raise ValueError("Incompatible source checkpoint")
            continue
        recipes=pickle.loads(seed_raw)
        if len(recipes)!=n:
            raise ValueError("Native source inventory is incomplete")
        tables=defaultdict(dict)
        unknown=defaultdict(dict)
        coeffs=vector[offset:offset+n]
        for start in range(0,n,32):
            seed={}
            for word,c in zip(recipes[start:start+32],coeffs[start:start+32],strict=True):
                if c:
                    for w,sign in alg.parity_project({word:1},-1).items():
                        combine(seed,w,int(c)*sign)
            image=quantum.act(seed,1,3) if kind=="second_Q1" else alg.differential(seed)
            for word,v in image.items():
                species=profile(tuple(L for trace in word for L in trace))
                t=target_ids.get(species)
                dest_table=tables[t] if t is not None else unknown[species]
                value=Fraction(v)
                combine(dest_table,encode(word,ids),value.numerator*pow(value.denominator,-1,PRIME))
        outputs={str(t):write_expr(dest/f"target-{t:02}.gz",table) for t,table in tables.items() if table}
        # These unprojected species lie outside the character-positive highest-weight inventory.
        unlisted=[]
        for j,(species,table) in enumerate(sorted(unknown.items())):
            if table:
                item=write_expr(dest/f"other-{j:02}.gz",table)
                item.update(file=f"other-{j:02}.gz",profile=species)
                unlisted.append(item)
        save(receipt,{"inputs":contract,"nonzero_variables":int(np.count_nonzero(coeffs)),
                      "targets":outputs,"other_profiles":unlisted})
        print(kind,i,n,len(outputs),sum(v["terms"] for v in outputs.values()),len(unlisted),flush=True)


def projected(expr, descriptor, pr, letters, size):
    # The pinned C++ highest-weight projector acts on the original rational word rule reduced in the production field.
    out={}
    words=list(expr)
    _,ids,_=pr.alphabet(4)
    for begin in range(0,len(words),size):
        raw={decode(w,letters):expr[w] for w in words[begin:begin+size]}
        for word,c in pr.project(raw,descriptor,PRIME).items():
            combine(out,encode(word,ids),c)
    return out


def outside(package, archive, supplied, folder, size, output):
    """Test every retained species outside the two native target inventories."""
    plans, pr, _, _, _ = setup(package)
    from g2_full_classical_screen_v1 import sector
    letters, _, _ = pr.alphabet(4)
    _, vector_pin = load_vector(archive, supplied)
    records = []
    for kind, plan in zip(KINDS, plans, strict=True):
        order = 1 if kind == "first" else 2
        target = plans[0 if order == 1 else 1]
        descriptor = sector(tuple(target["mu"]), 10 if order == 1 else 9)
        for source in plan["sources"]:
            i = source["index"]
            directory = source_folder(folder, kind, i)
            record = read(directory / "result.json")
            if (record["inputs"]["vector"] != vector_pin or record["inputs"]["kind"] != kind
                    or record["inputs"]["index"] != i):
                raise ValueError("The unlisted source action refers to a different vector or profile")
            for item in record["other_profiles"]:
                degrees = sorted(d for (_, d), n in item["profile"] if d for copy in range(n))
                if degrees != [1, 3] or target["mu"][0] != target["mu"][1]:
                    raise ArithmeticError("Unlisted profile requires a separate highest-weight test")
                expr = dict(read_expr(directory / item["file"], item))
                if projected(expr, descriptor, pr, letters, size):
                    raise ArithmeticError("The dotted-singlet projection has a nonzero exterior profile")
                records.append({"kind":kind, "source":i, **item, "projected_terms":0})
    save(output, {"prime": PRIME, "vector_sha256": vector_pin, "source_profile_files": records,
                  "distinct_profiles": len({json.dumps(x["profile"]) for x in records}),
                  "unprojected_terms": sum(x["terms"] for x in records), "projected_terms": 0})


def apply(package,archive,supplied,folder,order,target,size,batch,output,affine):
    plans,pr,_,_,profile=setup(package)
    from g2_full_classical_screen_v1 import sector
    import su3_correction_map_v2 as first_map
    import su3_second_correction_map_v1 as second_map
    from native_su_values_v1 import evaluate
    principal=plans[0 if order==1 else 1]
    letters,ids,_=pr.alphabet(4)
    description=principal["targets"][target]
    frame=(first_map.target_frame(description) if order==1 else second_map.target_frame(principal,target))[0]
    _,vector_pin=load_vector(archive,supplied)
    pre={}
    used=[]
    for kind in (("first",) if order==1 else ("second_Q0","second_Q1")):
        plan=plans[KINDS.index(kind)]
        for source in plan["sources"]:
            i=source["index"]
            ptr=source_folder(folder,kind,i)
            record=read(ptr/"result.json")
            if record["inputs"]["vector"]!=vector_pin or record["inputs"]["kind"]!=kind or record["inputs"]["index"]!=i:
                raise ValueError("Mismatched native source action")
            item=record["targets"].get(str(target))
            if item:
                for key,c in read_expr(ptr/f"target-{target:02}.gz",item):
                    combine(pre,key,c)
                used.append([kind,i,item["terms"],item["sha256"]])
    descriptor=sector(tuple(principal["mu"]),10 if order==1 else 9)
    projected_values=projected(pre,descriptor,pr,letters,size)
    before_rhs=len(projected_values)
    if affine:
        rhs_path=package/"quantum_source"/f"Q{order}.json.gz"
        raw=rhs_path.read_bytes()
        if sha256(raw).hexdigest()!=read(package/"quantum_source/result.json")["files"][rhs_path.name]:
            raise ValueError("Original quantum source changed")
        wanted=tuple((tuple(k),n) for k,n in description["profile"])
        for c,t in json.loads(gzip.decompress(raw))["terms"]:
            word=tuple(tuple((a,b,tuple(th)) for a,b,th in trace) for trace in t)
            if profile(tuple(L for trace in word for L in trace))==wanted:
                v=Fraction(c)
                combine(projected_values,encode(word,ids),v.numerator*pow(v.denominator,-1,PRIME))
    words=list(projected_values)
    values=np.zeros(frame.ncols,dtype=np.int64)
    for start in range(0,len(words),batch):
        expr={decode(w,letters):projected_values[w] for w in words[start:start+batch]}
        values=(values+evaluate([expr],frame)[0])%PRIME
    actual=np.asarray(values,dtype="<u4")
    out={"prime":PRIME,"vector_sha256":vector_pin,"order":order,"target":target,"affine":affine,
         "target_dimension":description["dimension"],"native_coordinates":frame.ncols,"unprojected_words":len(pre),
         "projected_words":before_rhs,"residual_trace_words":len(words),"structural_inputs":used,
         "nonzero_evaluations":int(np.count_nonzero(actual)),"residue_sha256":sha256(actual.tobytes()).hexdigest()}
    if supplied is None and affine and out["nonzero_evaluations"]:
        raise ArithmeticError(("The coupled production vector failed the original native target",order,target,out))
    save(output,out)
    print(order,target,len(pre),before_rhs,len(words),out["nonzero_evaluations"],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--package",type=Path,required=True)
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--vector",type=Path)
    p.add_argument("--folder",type=Path,required=True)
    sub=p.add_subparsers(dest="task",required=True)
    a=sub.add_parser("prepare")
    a.add_argument("kind",choices=KINDS)
    a.add_argument("--sources",type=int,nargs="+")
    c=sub.add_parser("outside")
    c.add_argument("--project-batch",type=int,default=256)
    c.add_argument("--out",type=Path,required=True)
    b=sub.add_parser("apply")
    b.add_argument("--order",type=int,choices=(1,2),required=True)
    b.add_argument("--target",type=int,required=True)
    b.add_argument("--project-batch",type=int,default=256)
    b.add_argument("--evaluate-batch",type=int,default=128)
    b.add_argument("--linear",action="store_true")
    b.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    if args.task=="prepare":
        prepare(args.package.resolve(),args.archive,args.vector,args.kind,args.folder,args.sources)
    elif args.task=="outside":
        outside(args.package.resolve(),args.archive,args.vector,args.folder,args.project_batch,args.out)
    else:
        apply(args.package.resolve(),args.archive,args.vector,args.folder,args.order,args.target,
              args.project_batch,args.evaluate_batch,args.out,not args.linear)
