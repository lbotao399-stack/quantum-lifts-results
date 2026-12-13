"""Independent complete highest-seed, literal-transfer and compact-map checks.

Tuple exterior arithmetic reconstructs every complete highest seed and every
marked factor. A separate inverse-preimage engine validates every saved
native transfer coefficient. Exact FLINT products then test every transfer
row on every scalar column, merging all spectator plans before acceptance.
"""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction
from functools import cache
import gzip
from hashlib import sha256
import heapq
from itertools import combinations
import json
from math import lcm,prod
import os
from pathlib import Path
import resource
import signal
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic,monotonic_ns,process_time_ns

from flint import fmpq,fmpq_mat
from ten_type_native import Native,HERE,ROOT,TYPES,OUTPUT,mask_word
from scalar_pilot_review import nullspace


def digest(path):
    value=sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(2**20),b""):
            value.update(block)
    return value.hexdigest()


def write(path,value):
    pending=path.with_suffix(path.suffix+".writing")
    pending.write_text(json.dumps(value,indent=2)+"\n")
    pending.replace(path)


def rational(value):
    return fmpq(value.numerator,value.denominator) if isinstance(value,Fraction) else fmpq(value)


def add(target,key,row,coefficient=1):
    if not coefficient:return
    coefficient=rational(coefficient)
    previous=target.get(key)
    result=([coefficient*x for x in row] if previous is None
            else [a+coefficient*b for a,b in zip(previous,row)])
    if any(result):target[key]=result
    elif previous is not None:del target[key]


def text_open(path):
    return gzip.open(path,"rt") if path.suffix==".gz" else path.open()


def saved_path(directory,name):
    plain=directory/name
    compressed=plain.with_suffix(plain.suffix+".gz")
    if plain.exists():return plain
    assert compressed.exists(),str(plain)
    return compressed


def read_plans(path):
    with path.open() as stream:
        count,width,copies=map(int,stream.readline().split())
        plans=[];offset=0
        for line in stream:
            fields=line.split();assert len(fields)==6
            index,label,scalar_count,couplings,start,size=fields
            assert len(label)==4
            plan=dict(index=int(index),weight=tuple(map(int,label)),copies=int(scalar_count),
                      couplings=int(couplings),offset=int(start),width=int(size))
            assert plan["index"]==len(plans) and plan["offset"]==offset
            assert plan["width"]==plan["copies"]*plan["couplings"]>0
            offset+=plan["width"];plans.append(plan)
        assert len(plans)==count and offset==width
    return plans,width,copies


def read_kernel(directory,width,copies):
    receipt_path=directory/"kernel-receipt.json"
    receipt=json.loads(receipt_path.read_bytes())
    path=directory/"kernel.txt"
    assert digest(path)==receipt["kernel_sha256"]
    assert digest(directory/"selected.txt")==receipt["selected_sha256"]
    assert receipt["passed"] and receipt["columns"]==width and receipt["candidate_kernel_columns"]==copies
    with path.open() as stream:
        assert list(map(int,stream.readline().split()))==[width,copies]
        kernel=[list(map(int,line.split())) for line in stream]
    assert len(kernel)==width and all(len(row)==copies for row in kernel)
    free,scales=receipt["free_coordinates"],list(map(int,receipt["positive_independence_minor"]))
    assert len(free)==len(scales)==copies and len(set(free))==copies and all(x>0 for x in scales)
    for i,position in enumerate(free):
        assert 0<=position<width
        assert kernel[position]==[scales[i]*int(i==j) for j in range(copies)]
    with (directory/"selected.txt").open() as stream:
        columns,rank,expected=map(int,stream.readline().split())
        assert columns==width and expected==copies and rank==width-copies
        rows=[];labels=[]
        for line in stream:
            fields=line.split();assert len(fields)==width+3
            labels.append(tuple(map(int,fields[:3])));rows.append(fields[3:])
        assert len(rows)==len(set(labels))==rank
    product=fmpq_mat(rows)*fmpq_mat(kernel)
    assert all(not product[i,j] for i in range(rank) for j in range(copies))
    return kernel,dict(free_coordinates=free,positive_diagonal_minor=list(map(str,scales)),
                       exact_independence_determinant=str(prod(scales)),
                       all_selected_equation_residuals_zero=True,selected_rows=rank,
                       kernel_receipt_sha256=digest(receipt_path))


class CompactReview:
    def __init__(self,extra_path):
        self.native=Native()
        inherited_path=ROOT/"algorithms/f4_seventh_extension_20261212/receipt.json"
        inherited=json.loads(inherited_path.read_bytes())
        assert digest(extra_path)==inherited["sha256"]["extra.dat"]
        values=list(map(int,extra_path.read_text().split()))
        assert len(values)>=121
        matrix=values[:16]
        raw=[[Fraction(str(self.native.inverse_coroots[i,j])) for i in range(4)] for j in range(4)]
        for i in range(4):
            for j in range(4):
                assert matrix[4*i+j]==2*sum(raw[i][a]*raw[j][b]*self.native.inverse.get((a,b),0)
                                          for a in range(4) for b in range(4))
        assert [tuple(values[16+2*i:18+2*i]) for i in range(52)]==self.native.theta
        assert values[120]==53 and len(values)==121+5*53
        self.types=[(tuple(values[121+5*i:125+5*i]),values[125+5*i]) for i in range(53)]
        assert sum(copies for weight,copies in self.types)==202
        assert self.types==sorted(self.types)
        self.words=defaultdict(list)
        for word in combinations(range(52),3):self.words[self.native.labels(word)].append(word)

    @cache
    def power(self,word,simple,exponent):
        if not exponent:return ((word,1),)
        result=Counter()
        for previous,coefficient in self.power(word,simple,exponent-1):
            for changed,value in self.native.action(self.native.data["raising"][simple],previous):
                result[changed]+=coefficient*value
        return tuple((changed,value) for changed,value in result.items() if value)

    def seeds(self,highest,spectator):
        words=self.words[tuple(a-b for a,b in zip(highest,spectator))]
        equations={}
        for column,word in enumerate(words):
            for simple,exponent in enumerate(spectator):
                for changed,value in self.power(word,simple,exponent+1):
                    equations.setdefault((simple,changed),[0]*len(words))[column]+=value
        kernel=nullspace(list(equations.values()),len(words))
        couplings=len(kernel[0]) if kernel else 0
        for column in range(couplings):
            denominator=lcm(*(row[column].denominator for row in kernel))
            for row in kernel:row[column]*=denominator
        return {word:[rational(x) for x in row] for word,row in zip(words,kernel) if any(row)},couplings,len(words)

    def marked(self,highest,seeds,spectator):
        colours,kernel=self.native.adjoint_seeds(highest,OUTPUT)
        assert len(colours)==1 and kernel==((Fraction(1),),)
        top=colours[0]
        @cache
        def descendant(colour):
            if colour==top:return seeds
            weight=tuple(a-b for a,b in zip(OUTPUT,self.native.labels((colour,))))
            denominator=self.native.casimir(highest)-self.native.casimir(weight)
            if denominator<=0:return {}
            result={}
            for raising in self.native.positive:
                lowering=self.native.opposite[raising]
                for previous in range(52):
                    coefficient=self.native.brackets[raising][previous].get(colour,0)
                    if not coefficient:continue
                    scale=-2*self.native.inverse[raising,lowering]*coefficient/denominator
                    for word,row in self.native.act_word(lowering,descendant(previous)).items():
                        add(result,word,row,scale)
            return result
        result={}
        for colour in range(52):
            for word,row in descendant(colour).items():
                for position,a in enumerate(word):
                    for changed,coefficient in self.native.brackets[colour][a].items():
                        add(result,(changed,word[:position]+word[position+1:]),row,(-1)**position*coefficient)
        descendant.cache_clear()
        for mark,word in result:
            assert self.native.labels((mark,)+word)==tuple(a-b for a,b in zip(OUTPUT,spectator))
        def act(root,values):
            changed={}
            for (mark,word),row in values.items():
                for other,coefficient in self.native.brackets[root][mark].items():
                    add(changed,(other,word),row,coefficient)
                for other,coefficient in self.native.action(root,word):
                    add(changed,(mark,other),row,coefficient)
            return changed
        for simple,power in enumerate(spectator):
            value=result
            for unused in range(power+1):value=act(self.native.data["raising"][simple],value)
            assert not value,"complete marked spectator highest presentation"
        return result


def read_factor(path,copies,types):
    result=defaultdict(lambda:defaultdict(dict));seen=set()
    with path.open() as stream:
        columns,rows=map(int,stream.readline().split());assert columns==copies
        for line in stream:
            fields=line.split();assert len(fields)==copies+4
            index,copy,mark,mask=map(int,fields[:4])
            assert 0<=index<len(types) and 0<=copy<types[index][1] and 0<=mark<52
            assert 0<=mask<2**52
            word=mask_word(mask);assert len(word)==2
            key=index,copy,mark,word;assert key not in seen;seen.add(key)
            row=[fmpq(value) for value in fields[4:]];assert any(row)
            result[index][copy][(mark,word)]=row
        assert len(seen)==rows
    return result,rows


def transfer_products(path,plan,kernel,copies,batch_width):
    block=fmpq_mat(kernel[plan["offset"]:plan["offset"]+plan["width"]])
    with text_open(path) as stream:
        count,width,offset=map(int,stream.readline().split())
        assert width==plan["width"] and offset==plan["offset"]
        previous=None;consumed=0
        while consumed<count:
            labels,rows=[],[]
            for unused in range(min(batch_width,count-consumed)):
                fields=stream.readline().split();assert len(fields)==width+2
                key=tuple(map(int,fields[:2]));assert previous is None or previous<key
                assert all(0<=mask<2**52 for mask in key)
                assert len(mask_word(key[0]))==2 and len(mask_word(key[1]))==4
                previous=key;labels.append(key);rows.append(fields[2:]);consumed+=1
            values=fmpq_mat(rows)*block
            for i,key in enumerate(labels):yield key,[values[i,j] for j in range(copies)]
        assert not stream.read().strip()


def full_transfer(directory,plans,kernel,copies,batch_width):
    output=[]
    for branch in range(5):
        streams=[];queue=[]
        for plan in plans:
            path=saved_path(directory,f'transfer-{plan["index"]}-{branch}.txt')
            stream=iter(transfer_products(path,plan,kernel,copies,batch_width));streams.append(stream)
            first=next(stream,None)
            if first is not None:heapq.heappush(queue,(first[0],plan["index"],first[1]))
        count=0
        while queue:
            key=queue[0][0];residual=[fmpq(0) for unused in range(copies)]
            while queue and queue[0][0]==key:
                unused_key,index,row=heapq.heappop(queue)
                residual=[a+b for a,b in zip(residual,row)]
                following=next(streams[index],None)
                if following is not None:heapq.heappush(queue,(following[0],index,following[1]))
            assert not any(residual),(branch,key,"complete native transfer residual")
            count+=1
        output.append(dict(branch=branch,complete_native_rows=count,all_scalar_columns=copies,
                           all_cross_plan_residuals_zero=True))
    return output


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--weight",type=int,nargs=4,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args();assert not args.output.exists()
    registration_path=HERE/"TEN_TYPE_COMPACT_REVIEW_REGISTRATION.json"
    registration=json.loads(registration_path.read_bytes())
    for relative,expected in registration["source_sha256"].items():assert digest(ROOT/relative)==expected
    highest=tuple(args.weight);assert highest in TYPES
    copies=TYPES[highest][0]
    character_path=ROOT/"algorithms/physical_to80_20261213/f4_schur333.json"
    assert digest(character_path)==registration["complete_character_sha256"]
    character=json.loads(character_path.read_bytes())
    assert next(row["multiplicity"] for row in character["decomposition"] if tuple(row["highest_weight"])==highest)==copies
    budget=registration["resources"]
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    resource.setrlimit(resource.RLIMIT_AS,(budget["address_space_bytes"],)*2)
    resource.setrlimit(resource.RLIMIT_CPU,(budget["cpu_seconds"],budget["cpu_seconds"]+1))
    started,cpu_started=monotonic_ns(),process_time_ns();deadline=monotonic()+budget["elapsed_seconds"]
    before_children=resource.getrusage(resource.RUSAGE_CHILDREN)
    def alarm(unused_signal,unused_frame):raise TimeoutError("Registered complete compact-review elapsed cap")
    signal.signal(signal.SIGALRM,alarm);signal.alarm(budget["elapsed_seconds"])
    result=dict(schema="f4-independent-complete-compact-review-v1",status="running",
                registration_sha256=digest(registration_path),input_weight=list(highest),
                complete_scalar_copies=copies,plan_checks=[],literal_transfer_checks=[],
                complete_scalar_membership_verified=False,complete_compact_marked_map_verified=False,
                coupled_rank_asserted=False,score_credit=0)
    args.output.parent.mkdir(parents=True,exist_ok=True);write(args.output,result)
    inputs={}
    try:
        plans,width,count=read_plans(args.work/"plans.txt");assert count==copies
        for name in ("plans.txt","kernel.txt","kernel-receipt.json","selected.txt","marked-factored.txt"):
            path=args.work/name;inputs[path]=digest(path)
        for plan in plans:
            for branch in range(5):
                for kind in ("candidate","transfer"):
                    path=saved_path(args.work,f'{kind}-{plan["index"]}-{branch}.txt')
                    inputs[path]=digest(path)
        extra_path=args.work.parent/"extra.dat";inputs[extra_path]=digest(extra_path)
        kernel,result["kernel_independence"]=read_kernel(args.work,width,copies)
        review=CompactReview(extra_path)
        saved,total_rows=read_factor(args.work/"marked-factored.txt",copies,review.types)
        index=0;offset=0;compared_rows=0
        for type_index,(spectator,spectator_copies) in enumerate(review.types):
            seeds,couplings,seed_words=review.seeds(highest,spectator)
            if not couplings:
                assert type_index not in saved
                continue
            assert index<len(plans)
            plan=plans[index]
            assert plan==dict(index=index,weight=spectator,copies=spectator_copies,
                              couplings=couplings,offset=offset,width=couplings*spectator_copies)
            marked=review.marked(highest,seeds,spectator)
            keys=sorted(marked)
            if keys:matrix=fmpq_mat([marked[key] for key in keys])
            for copy in range(spectator_copies):
                block=fmpq_mat([kernel[offset+c*spectator_copies+copy] for c in range(couplings)])
                expected={}
                if keys:
                    values=matrix*block
                    for i,key in enumerate(keys):
                        row=[values[i,j] for j in range(copies)]
                        if any(row):expected[key]=row
                assert expected==saved.get(type_index,{}).get(copy,{}),(spectator,copy,"complete marked factor")
                compared_rows+=len(expected)
            result["plan_checks"].append(dict(spectator_weight=list(spectator),all_spectator_copies=spectator_copies,
                    complete_exterior_seed_words=seed_words,independently_rebuilt_highest_couplings=couplings,
                    full_marked_seed_rows=len(marked),all_four_marked_presentations_passed=True,
                    every_scalar_column_compared=True))
            index+=1;offset+=plan["width"]
        assert index==len(plans) and offset==width and compared_rows==total_rows
        result.update(complete_spectator_types=53,complete_spectator_copies=202,
                      complete_compact_marked_rows=total_rows,all_compact_coefficients_equal=True)
        write(args.output,result)
        print(json.dumps(dict(input_weight=highest,compact_rows=total_rows,all_compact_coefficients_equal=True)),flush=True)
        with TemporaryDirectory(prefix="f4-independent-transfer-") as temporary:
            binary=Path(temporary)/"review-transfer"
            subprocess.run(["c++","-std=c++17","-O2",str(HERE/"review_transfer_preimages.cpp"),
                            "-lgmpxx","-lgmp","-lz","-o",str(binary)],check=True,capture_output=True,
                           timeout=max(1,deadline-monotonic()))
            for plan in plans:
                for branch in range(5):
                    candidate=saved_path(args.work,f'candidate-{plan["index"]}-{branch}.txt')
                    transfer=saved_path(args.work,f'transfer-{plan["index"]}-{branch}.txt')
                    check=subprocess.run([str(binary),str(candidate),str(transfer)],check=True,capture_output=True,text=True,
                                         timeout=max(1,deadline-monotonic()))
                    value=json.loads(check.stdout)
                    assert value["complete_plan_columns"]==plan["width"] and value["plan_offset"]==plan["offset"]
                    value.update(plan=plan["index"],branch=branch)
                    result["literal_transfer_checks"].append(value)
                write(args.output,result)
        result["global_transfer_checks"]=full_transfer(args.work,plans,kernel,copies,budget["transfer_row_batch_width"])
        assert all(digest(path)==value for path,value in inputs.items())
        children=resource.getrusage(resource.RUSAGE_CHILDREN)
        elapsed=monotonic_ns()-started
        total_cpu=(process_time_ns()-cpu_started)/10**9+(children.ru_utime-before_children.ru_utime)+(children.ru_stime-before_children.ru_stime)
        assert elapsed<=budget["elapsed_seconds"]*10**9 and total_cpu<=budget["cpu_seconds"]
        result.update(status="verified_full_type",complete_scalar_membership_verified=True,
                      complete_compact_marked_map_verified=True,
                      complete_input_sha256={str(path):value for path,value in inputs.items()},
                      elapsed_nanoseconds=elapsed,total_cpu_seconds=repr(total_cpu),
                      self_peak_resident_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      children_peak_resident_kib=children.ru_maxrss)
    except BaseException as error:
        result.update(status="incomplete",failure_type=type(error).__name__,failure=str(error))
        if isinstance(error,subprocess.CalledProcessError):
            result["failed_child_exit_code"]=error.returncode
            result["failed_child_stderr"]=(error.stderr.decode(errors="replace") if isinstance(error.stderr,bytes) else error.stderr or "")[-4000:]
        write(args.output,result);raise
    finally:signal.alarm(0)
    write(args.output,result)
    print(json.dumps({key:result[key] for key in ("status","input_weight","complete_scalar_copies", "complete_scalar_membership_verified","complete_compact_marked_map_verified")}),flush=True)


if __name__=="__main__":main()
