"""Deterministic weighted full trace products; no sampled value is consulted."""
from collections import Counter
from pathlib import Path
import json
import random
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'f4_complete_action_20261204'))
from native_jets import canonical_product
from literal_trace import validate_recipe


def recipes(count=8192,seed=202612051):
    bounds=json.loads((HERE.parent/'f4_action_completion_20261204/trace-partition-bounds.json').read_text())
    cases=[]
    for row in bounds['rows']:
        for marked in row['marked_cases']:
            if marked['upper_bound']:
                cases.append((tuple(row['trace_lengths']),marked['marked_trace_length'],marked['upper_bound']))
    total=sum(x[2] for x in cases)
    quotas=[count*x[2]//total for x in cases]
    order=sorted(range(len(cases)),key=lambda i:(-(count*cases[i][2]%total),i))
    for i in order[:count-sum(quotas)]:quotas[i]+=1
    rng=random.Random(seed); seen=set(); answer=[]; emitted=Counter()
    for k in range(1,count+1):
        active=[i for i in range(len(cases)) if emitted[i]<quotas[i]]
        case=max(active,key=lambda i:(k*quotas[i]-count*emitted[i],-i))
        lengths,marked,weight=cases[case]
        while True:
            slots=list(range(14));rng.shuffle(slots)
            odd=tuple(slots[:2]);even=[(i,) for i in slots[2:]];rng.shuffle(even)
            marked_tokens=[odd]+even[:marked-1];rng.shuffle(marked_tokens)
            traces=[tuple(marked_tokens)];position=marked-1
            remaining=list(lengths);remaining.remove(marked)
            for length in remaining:
                traces.append(tuple(even[position:position+length]));position+=length
            groups,phase=validate_recipe(tuple(traces))
            canonical,sign=canonical_product(groups)
            if sign and canonical not in seen:
                seen.add(canonical);break
        emitted[case]+=1
        answer.append({'index':len(answer),'trace_lengths':list(lengths),'marked_trace_length':marked,
                       'traces':traces,'case':case})
    return answer


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--count',type=int,default=8192);parser.add_argument('--seed',type=int,default=202612051)
    args=parser.parse_args();value=recipes(args.count,args.seed)
    args.output.write_text(json.dumps(value,separators=(',',':'))+'\n')
    print(json.dumps({'recipes':len(value),'output':str(args.output)}))
