"""Reconstruct the complete rational Ward kernel from full native modular equations.
The modular basis is a candidate only. Exact residuals on every original row,
identity free coordinates, and a maximal modular minor certify completeness.
No cochain projection or restriction of the native domain.
"""
from math import isqrt,gcd
from pathlib import Path
from fractions import Fraction
import subprocess,tempfile
from flint import fmpq

def reconstruct(x,m):
    x%=m
    if not x:return fmpq(0)
    bound=isqrt(m//2)
    r0,r1=m,x;s0,s1=0,1
    while abs(r1)>bound:
        q=r0//r1
        r0,r1=r1,r0-q*r1
        s0,s1=s1,s0-q*s1
    if s1<0:r1,s1=-r1,-s1
    if not (0<s1<=bound and gcd(r1,s1)==1 and (r1-x*s1)%m==0):
        return None
    return fmpq(r1,s1)

def solve(rows,N,target,primes=(998244353,999999937,1000003,1000033)):
    all_rows=[{j:Fraction(str(v)) for j,v in row.items() if v} for row in rows]
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'ward'
        subprocess.run(['g++','-std=c++17','-O3',str(Path(__file__).with_name('ward_kernel_mod.cpp')),'-o',str(exe)],check=True)
        modulus=1;combined=None;free=None;receipts=[]
        for p in primes:
            if any(v.denominator%p==0 for row in all_rows for v in row.values()):continue
            inp=[f'{len(rows)} {N} {target} {p}']
            for row in all_rows:
                inp.append(str(len(row))+' '+' '.join(f'{j} {v.numerator*pow(v.denominator,-1,p)%p}' for j,v in sorted(row.items())))
            z=subprocess.run([str(exe)],input='\n'.join(inp)+'\n',text=True,stdout=subprocess.PIPE,check=True)
            lines=z.stdout.splitlines();rank,processed,ops=map(int,lines[0].split())
            receipts.append(dict(prime=p,rank=rank,processed_rows=processed,eliminations=ops))
            print('WARD_MOD_RECEIPT',receipts[-1],flush=True)
            if rank!=target:continue
            f=list(map(int,lines[1].split()));s=N-target
            assert len(f)==s and len(set(f))==s and len(lines)==N+2
            V=[list(map(int,line.split())) for line in lines[2:]]
            assert all(len(row)==s for row in V)
            assert all(V[j]==[int(k==i) for k in range(s)] for i,j in enumerate(f))
            if free is None:free=f
            if f!=free:continue
            if combined is None:combined=V;modulus=p
            else:
                inv=pow(modulus,-1,p)
                combined=[[x+modulus*((y-x)*inv%p) for x,y in zip(a,b)] for a,b in zip(combined,V)]
                modulus*=p
            W=[[reconstruct(x,modulus) for x in row] for row in combined]
            if any(x is None for row in W for x in row):continue
            assert all(W[j]==[int(k==i) for k in range(s)] for i,j in enumerate(free))
            exact_rows=[{j:fmpq(v.numerator,v.denominator) for j,v in row.items()} for row in all_rows]
            if not all(sum(v*W[j][k] for j,v in row.items())==0 for row in exact_rows for k in range(s)):
                print('WARD_RATIONAL_RESIDUAL_REJECTED',modulus,flush=True);continue
            return free,dict(enumerate(W)),dict(modulus=str(modulus),modular_trials=receipts,
                    exact_original_row_checks=len(rows)*s,rank=target,free_coordinates=free)
    raise ValueError('no complete exact Ward kernel reconstructed; no membership claim')

def control():
    # Full 4-column rational kernel with two nontrivial free coordinates,
    # a redundant original tail, and a denominator requiring reconstruction.
    rows=[{0:2,1:3,2:5,3:7},{1:11,2:13,3:17},{0:2,1:14,2:18,3:24}]
    f,W,rec=solve(rows,4,2)
    assert f==[2,3]
    assert W=={0:[fmpq(-8,11),fmpq(-13,11)],1:[fmpq(-13,11),fmpq(-17,11)],2:[1,0],3:[0,1]}
    print('WARD_KERNEL_CONTROL',rec)
if __name__=='__main__':control()
