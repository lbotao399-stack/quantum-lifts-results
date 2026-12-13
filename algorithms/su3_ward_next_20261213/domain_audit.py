"""Independent exact native symbol inventory (no supercharge imports).
All label multisets are sorted by (degree,dotted slots,flavour tuple), as
in the pinned production driver. The literal eight-colour count is obtained
using falling factorials for repeated odd labels, not by evaluating Q.
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import perm,prod
import json

def inventory():
    letters=[(a,b,S) for n in range(1,13) for a in range(n+1)
       for b in range(n-a+1) for S in combinations(range(3),n-a-b)]
    degrees=[a+b+len(S) for a,b,S in letters]
    out={n:Counter() for n in range(5,13)}
    for i,x in enumerate(letters):
        for j in range(i,len(letters)):
            d=degrees[i]+degrees[j]
            if d>12:break
            y=letters[j]
            for I in [(i,j)]+[(i,j,k) for k in range(j,len(letters)) if d+degrees[k]<=12]:
                n=sum(degrees[k] for k in I)
                if n<5:continue
                ls=tuple(letters[k] for k in I)
                if any(sum(t in l[2] for l in ls)<(1 if t==1 else 2) for t in range(3)):
                    continue
                k=len(I); o=out[n]
                o[f"multisets_{k}"]+=1
                odd_counts=Counter(l for l in ls if len(l[2])%2==0)
                o[f"full_inputs_{k}"]+=8**(k-sum(odd_counts.values()))*prod(perm(8,m) for m in odd_counts.values())
                for cs in ((2,0),) if k==2 else ((2,2,0),(2,4,0),(2,0,2)):
                    odd=[(l,c) for l,c in zip(ls,cs) if len(l[2])%2==0]
                    if len(odd)==len(set(odd)):o[f"probe_inputs_{k}"]+=1
    return out

if __name__=="__main__":
    data=inventory()
    assert tuple(sum(data[n][key] for n in (5,6,7)) for key in ("multisets_2","multisets_3","full_inputs_2","full_inputs_3"))==(18,176,1152,89152)
    assert [tuple(data[n][key] for key in ("multisets_2","multisets_3","full_inputs_2","full_inputs_3","probe_inputs_2","probe_inputs_3")) for n in (8,9,10)]==[(26,432,1664,219904,26,1284),(45,1089,2880,555328,45,3242),(75,2372,4800,1210880,75,7072)]
    assert [tuple(data[n][key] for key in ("multisets_2","multisets_3","full_inputs_2","full_inputs_3","probe_inputs_2","probe_inputs_3")) for n in (11,12)]==[(112,4662,7168,2381568,112,13930),(164,8454,10496,4320768,164,25275)]
    print(json.dumps(data,indent=2))
