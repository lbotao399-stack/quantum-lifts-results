"""Rational independent review: recover the pinned two ghost seeds, check
every native equation, and find a pure metric-contraction minor.
This does not use the scalar-bracket matrix or its old modular pivots.
"""
from fractions import Fraction
from itertools import permutations
from pathlib import Path
from hashlib import sha256
import argparse, json, os, subprocess, sys
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'f4_seventh_extension_20261212'
sys.path.insert(0,str(OLD))
from rebuild import recover,TYPES
from read_kernel import kernel

CPP=r'''
#include "core.h"
#include "big.h"
int main(){
 init();extra();
 for(W label:vector<W>{{0,0,0,0},{0,0,0,2}}){
   Ghost G(label);assert(G.dim==1);
   map<M,QQ> result;
   for(int a=0;a<52;a++)for(auto&[m,x]:G.y[a].num){
      vector<int> word;
      for(int c=0;c<52;c++)if((m>>c)&1)word.push_back(c);
      assert(word.size()==5&&x.size()==1);
      for(int b=0;b<52;b++)if(D[a][b])
        for(int j=0;j<5;j++)if(B[b][word[j]]){
          // Full original inverse metric, ordinary ordered-word sign.
          M key=0;for(int k=0;k<5;k++)if(k!=j)key|=bit(word[k]);
          QQ val=QQ(x[0])/G.y[a].d;
          val*=D[a][b]*B[b][word[j]]*(j%2?-1:1);
          result[key]+=val/2;
        }
   }
   for(auto&[m,q]:result)if(q!=0)cout<<str(label)<<" "<<m<<" "<<q<<'\n';
 }
}
'''

def run(args, **kw):
    return subprocess.run(list(map(str,args)),check=True,**kw)
def determinant(a):
    n=len(a)
    return sum((-1)**sum(q[i]>q[j] for i in range(n) for j in range(i+1,n))*
       product(a[i][q[i]] for i in range(n)) for q in permutations(range(n)))
def product(xs):
    p=1
    for x in xs:p*=x
    return p

def main():
    assert __debug__
    ap=argparse.ArgumentParser();ap.add_argument('--work',required=True,type=Path)
    a=ap.parse_args();w=a.work.resolve();w.mkdir(parents=True,exist_ok=False)
    sys.set_int_max_str_digits(0)
    os.chdir(w)
    run([sys.executable,OLD/'prepare.py'])
    run(['g++','-O3','-std=c++17',OLD/'mix.cpp','-o','mix'])
    Path('trace_exact.cpp').write_text(CPP)
    run(['g++','-O3','-std=c++17','-I',OLD,'trace_exact.cpp','-o','trace_exact','-lgmpxx','-lgmp'])
    for p in (1009,1048571):
        Path('seed'+str(p)).mkdir()
        for i in (0,2):
            run(['./mix',i,i,p])
    Path('exact').mkdir()
    for label in ('0000','0002'):
        assert TYPES[label]['count']==2
        recover(label,TYPES[label])
    with open('trace-exact.txt','w') as out:run(['./trace_exact'],stdout=out)
    K=[list(map(int,l.split())) for l in kernel().splitlines()]
    assert len(K)==239
    # Original coordinates have one ghost copy in both types.
    dims={'0000':(0,4),'0002':(4,9)}
    candidates=[];counts={k:0 for k in dims}
    for l in Path('trace-exact.txt').read_text().splitlines():
        label,mask,q=l.split();q=Fraction(q);assert q
        off,n=dims[label];counts[label]+=1
        for i in range(n):
            candidates.append(((label,int(mask),i),[q*x for x in K[off+i]]))
    assert counts=={'0000':1,'0002':149},counts
    # Direct exact row selection by rational elimination, not a modular pivot.
    basis={};rows=[];labels=[]
    for label,row in candidates:
        v=row[:]
        for j,b in sorted(basis.items()):
            v=[x-v[j]*y for x,y in zip(v,b)]
        if not any(v):continue
        j=next(i for i,x in enumerate(v) if x)
        basis[j]=[x/v[j] for x in v];rows.append(row);labels.append(label)
        if len(rows)==5:break
    assert len(rows)==5
    d=determinant(rows);assert d
    residues={str(p):int(d.numerator%p*pow(d.denominator,-1,p)%p) for p in (1009,1048571)}
    assert all(residues.values())
    result={'kernel_sha256':sha256(kernel()).hexdigest(),
      'authenticated_seed_sha256':{label:sha256(Path('exact',label).read_bytes()).hexdigest() for label in dims},
      'native_trace_rows':counts,'literal_coefficient_witnesses':len(candidates),
      'pure_trace_rank':5,'selected_rows':labels,
      'minor_matrix_mod_prime':{str(p):[[x.numerator%p*pow(x.denominator,-1,p)%p for x in row] for row in rows] for p in (1009,1048571)},
      'determinant_numerator_sha256':sha256(str(d.numerator).encode()).hexdigest(),
      'determinant_denominator':str(d.denominator),'determinant_numerator_digits':len(str(abs(d.numerator))),
      'determinant_residues':residues,'score_change':0}
    Path('exact-receipt.json').write_text(json.dumps(result,indent=2)+'\n')
    print('EXACT_TRACE_RECEIPT '+json.dumps(result),flush=True)

if __name__=='__main__':main()
