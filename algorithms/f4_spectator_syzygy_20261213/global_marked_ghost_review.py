"""Check all adjoint components against the complete literal ghost tensors.

The independent implementation derives every adjoint seed by rational RREF,
uses tuple exterior signs and the original invariant metric, and reconstructs
all 52 colours. The saved selected factor is checked against that complete
decomposition. No isolated component is used to certify completeness.
"""
import argparse
from fractions import Fraction
from functools import cache
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
from time import monotonic_ns,process_time_ns

import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"f4_matter_extension_20261213"))
from ten_type_native import Native,HERE,ROOT,TYPES as TEN_TYPES,add,clean,mask_word
from ten_type_ghost_review import read_components as read_ten_components


def read_components(path, types):
    result={}
    opener=gzip.open(path,"rt") if path.suffix==".gz" else path.open()
    with opener as stream:
        assert int(stream.readline())==len(types)
        for _ in types:
            header=list(map(int,stream.readline().split()))
            highest=tuple(header[:4]);dimension,copies,count=header[4:]
            assert types[highest]==(copies,dimension) and highest not in result
            outputs={}
            for _ in range(count):
                fields=list(map(int,stream.readline().split()))
                weight=tuple(fields[:4]);couplings,rows=fields[4:]
                assert weight not in outputs and couplings>0
                polynomial={}
                for _ in range(rows):
                    fields=stream.readline().split();word=mask_word(int(fields[0]))
                    row=list(map(Fraction,fields[1:]))
                    assert len(row)==couplings*dimension and any(row) and word not in polynomial
                    polynomial[word]=row
                outputs[weight]=(couplings,polynomial)
            result[highest]=outputs
        assert not stream.read().strip()
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args();started=monotonic_ns();cpu=process_time_ns()
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    resource.setrlimit(resource.RLIMIT_AS,(12884901888,)*2)
    native=Native();types={}
    original={};archive=HERE/"data/marked-ghosts.txt.gz"
    assert sha256(archive.read_bytes()).hexdigest()=="94beeb117dcfa05263aa99ad6ce9129b465f956e6f44a67fcc53333cf4bf28a4"
    with gzip.open(archive,"rt") as stream:
        assert int(stream.readline())==190
        for _ in range(190):
            header=list(map(int,stream.readline().split()))
            highest=tuple(header[:4]);dimension,copies,rows,denominator=header[4:]
            assert highest not in types;types[highest]=(copies,dimension)
            wanted=dimension>0
            if wanted:
                contractions=[{} for _ in range(52)]
            for _ in range(rows):
                fields=stream.readline().split()
                if not wanted:continue
                mark=int(fields[0]);word=mask_word(int(fields[1]))
                row=[Fraction(int(value),denominator) for value in fields[2:]]
                assert len(row)==dimension
                for a in range(52):
                    add(contractions[a],word,row,native.metric.get((a,mark),0))
            if wanted:original[highest]=list(map(clean,contractions))
    assert len(types)==190 and sum(x[1]>0 for x in types.values())==97
    assert sum(x[1] for x in types.values())==182 and sum(x*y for x,y in types.values())==30112
    components=read_components(args.all,types)
    assert set(components)==set(types)
    ten=read_ten_components(HERE/"data/ten-type-ghost-all.txt.gz")
    assert all(components[k]==ten[k] for k in TEN_TYPES)
    records=[]
    for highest,(copies,dimension) in types.items():
        if not dimension:
            assert not components[highest]
            records.append({"input_weight":list(highest),"scalar_copies":copies,"ghost_copies":0,"all_adjoint_output_types":0})
            continue
        assert set(components[highest])==native.outputs(highest)
        rebuilt=[{} for _ in range(52)];component_rows=0;presentation_rows=0
        for output,(couplings,factor) in components[highest].items():
            top,seeds=native.adjoint_seeds(highest,output)
            assert seeds and len(seeds[0])==couplings
            top_rows={}
            for a in top:
                coefficients=[Fraction(0)]*couplings
                for b,seed in zip(top,seeds):
                    reflected,sign=native.theta[b]
                    scale=sign*native.metric.get((a,reflected),0)
                    coefficients=[x+scale*y for x,y in zip(coefficients,seed)]
                top_rows[a]={word:[sum(coefficients[i]*row[i*dimension+j]
                                      for i in range(couplings)) for j in range(dimension)]
                             for word,row in factor.items()}
                top_rows[a]=clean(top_rows[a])
            for word,row in factor.items():
                assert len(word)==4 and native.labels(word)==tuple(x-y for x,y in zip(output,(0,0,2,0)))
            for root,power in zip(native.data["raising"],(1,1,3,1)):
                value=factor
                for _ in range(power):value=native.act_word(root,value);presentation_rows+=len(value)
                assert not value,(highest,output,"A3 highest relation")
            bracket={}
            for word,row in factor.items():
                for i,a in enumerate(word):
                    for j in range(i+1,len(word)):
                        remainder=word[:i]+word[i+1:j]+word[j+1:]
                        for changed,value in native.brackets[a][word[j]].items():
                            add(bracket,(changed,remainder),row,(-1)**(i+j-1)*value)
            assert not clean(bracket),(highest,output,"A4 bracket")
            @cache
            def component(a):
                if a in top_rows:return top_rows[a]
                weight=tuple(x+y for x,y in zip(highest,native.labels((a,))))
                if native.height(weight)>=native.height(output):return {}
                denominator=native.casimir(output)-native.casimir(weight)
                if denominator<=0:return {}
                value={}
                for raising in native.positive:
                    lowering=native.opposite[raising]
                    for previous,coefficient in native.brackets[raising][a].items():
                        scale=2*native.inverse[raising,lowering]*coefficient/denominator
                        for word,row in native.act_word(lowering,component(previous)).items():
                            add(value,word,row,scale)
                return clean(value)
            for a in range(52):
                for word,row in component(a).items():add(rebuilt[a],word,row,1)
                component_rows+=len(component(a))
            component.cache_clear()
        rebuilt=list(map(clean,rebuilt))
        assert rebuilt==original[highest],(highest,"complete all-colour reconstruction")
        record={"input_weight":list(highest),"scalar_copies":copies,"ghost_copies":dimension,
                "all_adjoint_output_types":len(components[highest]),"all_reconstructed_colours":52,
                "original_contraction_rows":sum(map(len,original[highest])),
                "all_component_rows":component_rows,"intermediate_presentation_rows":presentation_rows,
                "all_adjoint_coupling_multiplicities":sum(c for c,_ in components[highest].values()),
                "exact_factor_rows":sum(len(f) for _,f in components[highest].values())}
        records.append(record);print(json.dumps(record),flush=True)
    plan=json.loads((HERE/"review_global_plan.json").read_text())
    observed={}
    for highest,outputs in components.items():
        for weight,(couplings,factor) in outputs.items():
            d=observed.setdefault(weight,[0,0,0,0])
            d[0]+=1;d[1]+=couplings;d[2]+=couplings*types[highest][0];d[3]+=types[highest][0]*types[highest][1]
    assert observed=={tuple(x["weight"]):[x["input_types"],x["adjoint_coupling_multiplicities"],x["scalar_factor_columns"],x["original_input_variables"]] for x in plan["output_checks"]}
    receipt={"passed":True,"records":records,"complete_input_types":190,"nonzero_input_types":97,
             "complete_ghost_columns":182,"complete_input_variables":30112,
             "all_adjoint_output_types":sum(len(x) for x in components.values()),
             "all_adjoint_coupling_multiplicities":sum(sum(c for c,_ in x.values()) for x in components.values()),
             "all_output_labels":len(observed),"all_ten_type_factors_identical":True,
             "exact_factor_rows":sum(x.get("exact_factor_rows",0) for x in records),
             "all_component_rows":sum(x.get("all_component_rows",0) for x in records),
             "all_original_contraction_rows":sum(x.get("original_contraction_rows",0) for x in records),
             "all_intermediate_presentation_rows":sum(x.get("intermediate_presentation_rows",0) for x in records),
             "source_sha256":{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),HERE/"ten_type_native.py",HERE/"scalar_pilot_review.py")},
             "input_sha256":{p.name:sha256(p.read_bytes()).hexdigest() for p in (args.all,archive,HERE/"review_global_plan.json",HERE/"data/ten-type-ghost-all.txt.gz")},
             "native_sha256":native.native_sha256,"elapsed_nanoseconds":monotonic_ns()-started,
             "cpu_nanoseconds":process_time_ns()-cpu,"peak_resident_kib":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
             "scope":"Complete literal ghost recoupling and independent full-colour reconstruction; not a scalar or coupled rank.","score_credit":0}
    args.output.write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps({k:v for k,v in receipt.items() if k!="records"}),flush=True)


if __name__=="__main__":main()
