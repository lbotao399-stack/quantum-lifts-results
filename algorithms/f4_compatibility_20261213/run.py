"""Unscored exact witness search for the two original F4 compatibility rows."""
import argparse
from fractions import Fraction
from functools import reduce
from hashlib import sha256
from itertools import permutations
from math import gcd
from pathlib import Path
import json, os, subprocess, sys, tempfile, time

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'f4_seventh_extension_20261212'
sys.path.insert(0,str(OLD))
from rebuild import read, normalize, TYPES
from read_kernel import kernel

def run(args, **kw):
    return subprocess.run(list(map(str,args)),check=True,**kw)

def residue(v,p):
    a=Fraction(v)
    return (a.numerator*pow(a.denominator,-1,p))%p

class Rows:
    def __init__(self,p):
        self.p=p; self.basis={}; self.witness=[]
    def add(self,row,label):
        p=self.p; row=[x%p for x in row]; original=row[:]
        for j,v in sorted(self.basis.items()):
            row=[(a-row[j]*b)%p for a,b in zip(row,v)]
        if not any(row): return
        j=next(i for i,x in enumerate(row) if x)
        z=pow(row[j],-1,p)
        self.basis[j]=[a*z%p for a in row]
        self.witness.append((label,original))
    def rank(self): return len(self.basis)
    def det5(self):
        assert self.rank()==5
        a=[r for _,r in self.witness]
        # Independent Leibniz determinant, not the elimination pivots.
        total=0
        for q in permutations(range(5)):
            v=(-1)**sum(q[i]>q[j] for i in range(5) for j in range(i+1,5))
            for i in range(5): v*=a[i][q[i]]
            total+=v
        assert total%self.p
        return total%self.p

def main():
    assert __debug__
    ap=argparse.ArgumentParser()
    ap.add_argument('--work',required=True,type=Path)
    args=ap.parse_args(); w=args.work.resolve();w.mkdir(parents=True,exist_ok=False)
    sys.set_int_max_str_digits(0)
    K0=[list(map(int,l.split())) for l in kernel().splitlines()]
    gcds=[reduce(gcd,(r[j] for r in K0)) for j in range(5)]
    assert all(gcds)
    K=[[a//g for a,g in zip(row,gcds)] for row in K0]
    entries=[]; off=0
    for i,line in enumerate((OLD/'full.txt').read_text().splitlines()):
        label,g,s,end=line.split();g,s,end=map(int,(g,s,end))
        assert off+s*g==end
        if g: entries.append((i,label,g,s,off))
        off=end
    assert len(entries)==35 and off==239
    os.chdir(w)
    run([sys.executable,OLD/'prepare.py'])
    for path,name,libs in [(OLD/'mix.cpp','mix',[]),(HERE/'trace.cpp','trace',[]),(HERE/'scalar.cpp','scalar',['-lgmpxx','-lgmp'])]:
        run(['g++','-O3','-std=c++17',path,'-o',name,*libs])
    primes=(1048571,1009)
    joint={p:Rows(p) for p in primes}
    trace={p:Rows(p) for p in primes}
    bylabel={a[1]:a for a in entries}
    # This is the old complete scalar-bracket test, not a new score claim.
    # The native four nonharmonic first-triple branches are precisely the
    # existing k rows. No cochain is replaced by an extracted component.
    with open('scalar-rows.txt','w') as out: run(['./scalar'],stdout=out)
    for line in Path('scalar-rows.txt').read_text().splitlines():
        label,i,m,*v=line.split()
        if label not in bylabel: continue
        _,_,g,s,o=bylabel[label];assert len(v)==s
        for p in primes:
            try: a=[residue(x,p) for x in v]
            except ValueError: continue
            for j in range(g):
                row=[sum(a[t]*K[o+t*g+j][h] for t in range(s))%p for h in range(5)]
                joint[p].add(row,['k',label,int(i),int(m),j])
    matter={p:joint[p].rank() for p in primes}
    assert all(x==3 for x in matter.values()),matter
    for p in primes: Path('seed'+str(p)).mkdir()
    done=[]
    # Every original variable remains available; stopping is permitted
    # only at a full five-column witness, not at a guessed rank plateau.
    for idx,label,g,s,o in entries:
        report={'label':label,'ghost_copies':g,'scalar_copies':s}
        for p in primes:
            t=time.monotonic()
            with open(f'mix-{label}-{p}.log','w') as log:
                result=run(['./mix',idx,idx,p],stdout=subprocess.PIPE,stderr=log,text=True).stdout
            assert result.split()==[label,str(g),str(s),str(g*s)],result
            report[str(p)]={'seconds':time.monotonic()-t}
        n,raw=read(primes[0],label);assert n==g
        pivots,primary=normalize(primes[0],n,raw)
        for p in primes:
            n,raw=read(p,label);assert n==g
            keys,cols=normalize(p,n,raw,pivots);assert keys==pivots
            scales=TYPES[label]['scales'];assert len(scales)==g
            name=f'normalized-{label}-{p}.txt'
            with open(name,'w') as f:
                print(g,file=f)
                for (a,m),v in sorted(cols.items()):
                    print(a,m,*[(x*y)%p for x,y in zip(v,scales)],file=f)
            with open(f'trace-{label}-{p}.txt','w') as out:
                run(['./trace',p,name],stdout=out)
            lines=Path(f'trace-{label}-{p}.txt').read_text().splitlines()
            assert int(lines[0])==len(lines)-1
            report[str(p)]['nonzero_native_rows']=len(lines)-1
            for line in lines[1:]:
                m,*v=map(int,line.split());assert len(v)==g
                for i in range(s):
                    row=[sum(v[j]*K[o+i*g+j][h] for j in range(g))%p for h in range(5)]
                    lab=['S',label,m,i]
                    trace[p].add(row,lab);joint[p].add(row,lab)
            report[str(p)]['trace_rank_lower']=trace[p].rank()
            report[str(p)]['joint_rank_lower']=joint[p].rank()
        done.append(report);print(json.dumps(report),flush=True)
        if all(joint[p].rank()==5 for p in primes):break
    receipt={'kernel_sha256':sha256(kernel()).hexdigest(),
        'basis_column_gcds':[str(x) for x in gcds],
        'original_pair_coordinates':239,'old_kernel_columns':5,
        'old_matter_rank':matter,'processed_types':done,
        'all_types':len(done)==len(entries),'score_change':0,
        'prime_results':{str(p):{'trace_rank_lower':trace[p].rank(),
          'joint_rank_lower':joint[p].rank(),'witness':joint[p].witness,
          'determinant_mod_prime':joint[p].det5() if joint[p].rank()==5 else None}
          for p in primes}}
    receipt['full_rank_witness_both_primes']=all(joint[p].rank()==5 for p in primes)
    Path('receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print('COMPATIBILITY_RECEIPT '+json.dumps(receipt),flush=True)

if __name__=='__main__':main()
