"""Independent direct-matrix replay of every new Taylor symbol.

Unlike second_probe.py, never import Operators or Ward. Build color
coefficients with dual matrices, using trace contractions rather than
structure-constant loops. Use a different faithful single input triple
and one different triangle input. Native jet/Grassmann kernels and the
first-order coefficient packet are unchanged inputs.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations, product
import json
import os
from pathlib import Path
import resource
import signal
import sys
from time import monotonic_ns, process_time_ns

ROOT=Path(__file__).resolve().parents[2]
RUNTIME=ROOT/"algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work"
sys.path[:0]=[str(RUNTIME/"so8-bmn/vendor"),str(RUNTIME/"so8-protected")]
from q1d_exact import pair_terms
from q2d_exact import jet_terms,triple_rule

def E(a,b):return tuple(int(i==a and j==b) for i in range(3) for j in range(3))
def plus(A,B):return tuple(a+b for a,b in zip(A,B))
def scale(A,s):return tuple(s*a for a in A)
def mul(A,B):
    return tuple(sum(A[3*i+k]*B[3*k+j] for k in range(3)) for i in range(3) for j in range(3))
def bracket(A,B):return plus(mul(A,B),scale(mul(B,A),-1))
def tr(A,B):return sum(A[3*i+j]*B[3*j+i] for i in range(3) for j in range(3))
B=tuple(E(i,j) for i in range(3) for j in range(3) if i!=j)+(plus(E(0,0),scale(E(1,1),-1)),plus(E(1,1),scale(E(2,2),-1)))
D=tuple(scale(B[j],3) for j in (2,4,0,5,1,3))+(plus(scale(B[6],2),B[7]),plus(B[6],scale(B[7],2)))
assert [[tr(d,b) for b in B] for d in D]==[[3*int(i==j) for j in range(8)] for i in range(8)]
def det(A):
    A=[list(map(Fraction,row)) for row in A]
    out=Fraction(1)
    for i in range(len(A)):
        pivot=next((j for j in range(i,len(A)) if A[j][i]),None)
        if pivot is None:return 0
        if pivot!=i:A[i],A[pivot]=A[pivot],A[i];out=-out
        v=A[i][i];out*=v
        for j in range(i+1,len(A)):
            q=A[j][i]/v
            A[j]=[x-q*y for x,y in zip(A[j],A[i])]
    return int(out)
def faithful():
    rows=[]
    for d,e in ((0,2),(1,4),(2,0),(3,5),(4,1),(6,7)):
        x=(B[0],B[3],B[4])
        rows.append([tr(B[e],bracket(x[i],bracket(x[j],bracket(x[k],B[d])))) for i,j,k in permutations(range(3))])
    assert det(rows)==-9
    # Killing form equals 6 Tr in this algebra. The nonzero triangle
    # probe equals half the Killing-bracket contraction.
    triangle=3*tr(B[1],bracket(B[4],B[7]))
    assert triangle==3
    return {"tree_matrix":rows,"tree_determinant":-9,"triangle":triangle,
            "native_inputs":{"2":[4,1],"3":[2,5,1]}}

@cache
def joins(a,b):
    return tuple((i,Fraction(v,9)) for i in range(8) if (v:=tr(bracket(D[a],D[b]),B[i])))
@cache
def loops(a,b):
    return tuple((i,j,Fraction(v,9)) for i,j in product(range(8),repeat=2)
          if (v:=tr(bracket(B[i],D[a]),bracket(B[j],D[b]))))
@cache
def chains(a,b,c):
    return tuple((i,j,Fraction(v,27)) for i,j in product(range(8),repeat=2)
          if (v:=tr(D[b],bracket(bracket(B[i],D[a]),bracket(B[j],D[c])))))

def odd(t):return int(len(t[0][2])%2==0)
def canonical(w):
    # Stable insertion sort with exterior sign on adjacent odd swaps.
    arr=[];sign=1
    for t in w:
        pos=len(arr)
        while pos and arr[pos-1]>t:
            if odd(arr[pos-1]) and odd(t):sign=-sign
            pos-=1
        if odd(t) and ((pos and arr[pos-1]==t) or (pos<len(arr) and arr[pos]==t)):
            return (),0
        arr.insert(pos,t)
    return tuple(arr),sign

def add(out,w,v):
    if v:
        out[w]=out.get(w,0)+v
        if not out[w]:del out[w]
def term(out,w,v):
    z,s=canonical(w)
    if s:add(out,z,s*v)
def front(w,ordered):
    remaining=list(range(len(w)));sign=1
    for i in ordered:
        p=remaining.index(i)
        if odd(w[i]) and sum(odd(w[j]) for j in remaining[:p])%2:sign=-sign
        remaining.pop(p)
    return sign,tuple(w[j] for j in remaining)

def letter(x):return (x[0],x[1],tuple(x[2]))
PACKET=json.loads((ROOT/"algorithms/su_full_jet_census_20261206/data/ward-separation-degree12.json").read_bytes())
FIRST={(letter(x),letter(y)):Fraction(v) for tag,x,*rest in PACKET["coefficients"] if tag=="pair" for y,v in [rest]}
assert PACKET["degree"]==12 and PACKET["spin"]==0 and PACKET["flavour"]==1

def p0(w):
    out={};sgn=1
    for i,(l,a) in enumerate(w):
        x,y,S=l
        if x and 1 not in S:
            v=-sgn if 2 in S else sgn
            term(out,w[:i]+(((x-1,y,tuple(sorted(S+(1,)))),a),)+w[i+1:],v)
        if odd((l,a)):sgn=-sgn
    return out

def p1(w):
    out={}
    for i,j in combinations(range(len(w)),2):
        (x,a),(y,b)=w[i],w[j]
        s,rest=front(w,(i,j))
        counts=[int(k in x[2])+int(k in y[2])-int(k!=1) for k in range(3)]
        if any(k not in (0,1) for k in counts):continue
        swap=1 if odd(w[i]) and odd(w[j]) else -1
        if x==y and swap==-1:continue
        value=FIRST.get(tuple(sorted((x,y))),0)*(swap if x>y else 1)*s
        if not value:continue
        z=(x[0]+y[0],x[1]+y[1]+1,tuple(k for k in range(3) if counts[k]))
        for c,v in joins(a,b):term(out,((z,c),)+rest,value*v)
    return out

def q1(w):
    out={}
    for i,j in combinations(range(len(w)),2):
        (x,a),(y,b)=w[i],w[j]
        s,rest=front(w,(i,j))
        for v,L,M in pair_terms(x,y):
            for c,d,u in loops(a,b):term(out,((L,c),(M,d))+rest,s*v*u)
    return out

def q2(w):
    out={}
    for tri in combinations(range(len(w)),3):
      for m in tri:
        i,j=(k for k in tri if k!=m)
        (x,a),(y,b),(z,c)=w[i],w[m],w[j]
        s,rest=front(w,(i,m,j))
        rules=triple_rule(x[2],y[2],z[2])
        if not rules:continue
        for t,S,T in rules:
          for v,L,M in jet_terms((x[:2],y[:2],z[:2])):
            for k,l,u in chains(a,b,c):
                term(out,((L+(S,),k),(M+(T,),l))+rest,-s*t*v*u/6)
    return out

def compose(outer,inner,w):
    out={}
    for z,a in inner(w).items():
        for t,b in outer(z).items():add(out,t,a*b)
    return out

def defect(w):
    parts=[compose(a,b,w) for a,b in ((q2,p0),(p0,q2),(q1,p1),(p1,q1))]
    out={}
    for part in parts:
        for z,v in part.items():add(out,z,v)
    return out,parts

def run(args):
    if hasattr(os,"sched_getaffinity"):os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    resource.setrlimit(resource.RLIMIT_AS,(4*1024**3,4*1024**3))
    def timeout(*_):raise TimeoutError("registered cap")
    signal.signal(signal.SIGALRM,timeout);signal.alarm(args.seconds)
    t0,c0=monotonic_ns(),process_time_ns()
    counts=Counter();h=sha256()
    report={"degree":args.degree,"status":"incomplete","faithful":faithful(),"counts":counts,"score_change":0,"first_packet_sha256":sha256((ROOT/"algorithms/su_full_jet_census_20261206/data/ward-separation-degree12.json").read_bytes()).hexdigest()}
    try:
        letters=[(a,b,S) for n in range(1,args.degree+1) for a in range(n+1) for b in range(n-a+1) for S in combinations(range(3),n-a-b)]
        for k in (2,3):
          for ls in combinations_with_replacement(letters,k):
            if sum(a+b+len(S) for a,b,S in ls)!=args.degree:continue
            if any(sum(t in l[2] for l in ls)<(1 if t==1 else 2) for t in range(3)):continue
            w=tuple(zip(ls,(4,1) if k==2 else (2,5,1)))
            assert canonical(w)[1]
            counts[f"inputs_{k}"]+=1
            residual,parts=defect(w)
            counts["equations"]+=len(set().union(*(p.keys() for p in parts)))
            for i,p in enumerate(parts):counts[f"composite_{i}"]+=len(p)
            h.update(repr((w,tuple(tuple((z,str(c)) for z,c in sorted(p.items())) for p in parts))).encode())
            if residual:
                report["status"]="nonzero_native_defect"
                report["input"]=w
                report["residual_and_four_composites"]=[[{"word":z,"coefficient":str(v)} for z,v in sorted(p.items())] for p in [residual,*parts]]
                return report
        assert (counts["inputs_2"],counts["inputs_3"])=={5:(1,4),7:(12,140),8:(26,432),9:(45,1089),10:(75,2372),11:(112,4662),12:(164,8454)}[args.degree]
        report["status"]="complete_zero"
    except Exception as exc:report["error"]=repr(exc)
    finally:
        signal.alarm(0)
        report["composite_coefficient_sha256"]=h.hexdigest()
        report["resources"]={"wall_ns":monotonic_ns()-t0,"cpu_ns":process_time_ns()-c0,"peak_rss_bytes":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024}
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_text(json.dumps(report,indent=2)+"\n")
        print(json.dumps({k:v for k,v in report.items() if k!="residual_and_four_composites"}),flush=True)
    return report

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--degree",type=int,choices=(5,7,8,9,10,11,12),required=True)
    p.add_argument("--seconds",type=int,default=1800)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    assert 0<args.seconds<=1800
    result=run(args)
    if result["status"]!="complete_zero":raise SystemExit(1)
