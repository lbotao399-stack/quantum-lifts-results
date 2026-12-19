"""Restore the original old dual inputs, then evaluate literal native words.

The default run verifies an actual maximal-support old covector evaluation.
--all-inputs restores every old input, not just the inputs for that test.
No new cochain projection, scoring or discovery calculation is performed.
"""
from pathlib import Path
from hashlib import sha256
import argparse, json, os, subprocess, sys

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'f4_seventh_extension_20261212'
sys.path.insert(0,str(OLD))
from rebuild import recover, TYPES, PRIMES
from read_kernel import kernel

RESTORE=r'''
#include "core.h"
#include "big.h"
#include "exactscalar.h"
int main(int argc,char**argv){
 assert(argc==2);startq();
 string label=argv[1];bool found=false;
 for(auto t:types)if(str(t.wt)==label){
   assert(!found);found=true;
   QPack x=sq(t);QT base;
   for(int i=0;i<5;i++)for(auto&[m,v]:x[i])base[m|(M(i)<<60)]=v;
   saveq("qx/"+label,base);
   Ghost g(t.wt);assert(g.dim>0);
 }
 assert(found);
}
'''
# Separate coefficient-level control on the entire native adjoint metric.
# It uses the original dense bracket table directly, not the evaluator.
CONTROL=r'''
#include "core.h"
#include "big.h"
W negw(W a){return W{}-a;}
long long ht(W a){long long s=0;for(int i=0;i<4;i++)for(int j=0;j<4;j++)s+=(long long)H[i][j]*a[i];return s;}
QQ val[52][52];bool done[52][52];
int bottom=-1,top=-1;
QQ entry(int a,int b){
 if(done[a][b])return val[a][b];
 done[a][b]=true;
 QQ &v=val[a][b];
 if(w[a]+w[b]!=W{})return v;
 if(a==bottom){v=B[a][b];return v;}
 if(ht(w[a])<=ht(w[bottom]))return v;
 int den=18-c2(negw(w[a]));
 if(den<=0)return v;
 for(int e:pos){
   int f=-1;for(int k=0;k<24;k++)if(pos[k]==e)f=neg[k];
   assert(f>=0);
   for(auto [i,x]:Lie[f][a])for(auto [j,y]:Lie[e][b])
     v-=QQ(x*y*D[e][f])*entry(i,j)/den;
 }
 return v;
}
int main(){
 init();extra();
 for(int a=0;a<52;a++){
   if(bottom<0||ht(w[a])<ht(w[bottom]))bottom=a;
   if(top<0||ht(w[a])>ht(w[top]))top=a;
 }
 assert(w[bottom]+w[top]==W{}&&B[bottom][top]!=0);
 int check=0,nonzero=0;
 for(int a=0;a<52;a++)for(int b=0;b<52;b++){
   assert(entry(a,b)==B[a][b]);check++;nonzero+=B[a][b]!=0;
 }
 cout<<"NATIVE_ADJOINT_TRANSPORT "<<check<<" "<<nonzero<<'\n';
}
'''

def run(*args, **kw):
    return subprocess.run(list(map(str,args)),check=True,**kw)

def full_matter_control(work, top):
    """An actual original matter row, with a separate literal row generator.
    All seven active positions are included. Choose b in both scalar
    triples of the verified extremal control, so nonzero outputs all
    have the same extremal total scalar weight. This is a single input
    row test, not an assumption about other rows or unknowns.
    """
    from collections import Counter
    from fractions import Fraction
    from functools import cache
    from prepare import read_native
    data=read_native()
    br=[[{} for _ in range(52)] for _ in range(52)]
    for i,j,row in data['brackets']:
        br[i][j]=dict(row)
        br[j][i]={k:-v for k,v in row}
    inv=[(i,j,int(2*Fraction(v))) for i,j,v in data['inverse']]
    assert all(2*Fraction(v)==int(2*Fraction(v)) for i,j,v in data['inverse'])
    def word(m):
        return tuple(i for i in range(52) if m>>i&1)
    def mask(w):
        return sum(1<<i for i in w)
    def signed(w):
        if len(set(w))!=len(w):
            return (),0
        return tuple(sorted(w)),(-1)**sum(x>y for i,x in enumerate(w) for y in w[i+1:])
    @cache
    def fan(a,b):
        result=Counter()
        for i,j,d in inv:
            for u,x in br[i][a].items():
                for v,y in br[j][b].items():
                    result[u,v]+=d*x*y
                    result[v,u]+=d*x*y
        return {k:v for k,v in result.items() if v}
    def row(a,b,x,y,u,v):
        out=Counter()
        def put(c,X,Y,m):
            X,s=signed(X)
            Y,t=signed(Y)
            if not s*t:
                return
            for (p,q),f in fan(a,c).items():
                U,i=signed((p,)+u)
                V,j=signed((q,)+v)
                if i*j:
                    out[mask(X),mask(Y),mask(U),mask(V)]+=m*s*t*f*i*j
        put(b,x,y,3)
        for k in range(3):
            put(x[k],x[:k]+(b,)+x[k+1:],y,1)
            put(y[k],x,y[:k]+(b,)+y[k+1:],1)
        return {k:v for k,v in out.items() if v}
    def eval_old(keys):
        s=''.join(' '.join(map(str,k))+'\n' for k in keys)
        result=run('./eval-old','--old',input=s,text=True,capture_output=True).stdout
        vals=[tuple(map(Fraction,line.split())) for line in result.splitlines()]
        assert len(vals)==len(keys) and all(len(v)==5 for v in vals)
        return dict(zip(keys,vals))
    line=next(x for x in top.splitlines() if x.startswith('TOP '))
    fields=line.split()
    assert fields[1:4]==['0040','0020','0103'],fields[:4]
    X,U,V=map(int,fields[4:7])
    x,u,v=map(word,(X,U,V))
    assert len(x)==3 and len(u)==len(v)==5
    topkey=(X,X,U,V)
    old_top=eval_old([topkey])[topkey]
    assert any(old_top),'actual literal extremal input unexpectedly zero'
    # Complete reverse candidates incident on this actual nonzero old value.
    # Keep all 52 possible matter colours, three b choices, and 25 deletions.
    candidates=[]
    for b in x:
        for a in range(52):
            f=fan(a,b)
            for p in u:
                for q in v:
                    if f.get((p,q),0):
                        candidates.append((a,b,tuple(t for t in u if t!=p),
                                           tuple(t for t in v if t!=q)))
    attempts=[]
    values={}
    for a,b,u4,v4 in candidates:
        R=row(a,b,x,x,u4,v4)
        assert topkey in R
        assert all(k[:2]==(X,X) for k in R)
        missing=sorted(set(R)-set(values))
        if missing:
            values.update(eval_old(missing))
        expected=tuple(sum(c*values[k][j] for k,c in R.items()) for j in range(5))
        source=(a,b,X,X,mask(u4),mask(v4))
        raw=run('./eval-old','--matter',input=' '.join(map(str,source))+'\n',
                text=True,capture_output=True).stdout
        actual=tuple(map(Fraction,raw.split()))
        assert len(actual)==5 and actual==expected
        attempts.append({'source':source,'old_words':len(R),'nonzero':any(actual)})
        if any(actual):
            return {'source':source,'full_reverse_candidate_count':len(candidates),
                    'attempts':attempts,'actual_coefficients':list(map(str,actual)),
                    'literal_row':[[*k,c,*map(str,values[k])] for k,c in sorted(R.items())],
                    'arithmetic':'2F numerator, all seven positions; all five actual old columns',
                    'scope':'one full literal native matter source row; no augmented decision'}
    return {'full_reverse_candidate_count':len(candidates),'attempts':attempts,
            'scope':'all listed incident rows zero; no augmented decision'}

def main():
    assert __debug__
    sys.set_int_max_str_digits(0)
    ap=argparse.ArgumentParser()
    ap.add_argument('--work',required=True,type=Path)
    ap.add_argument('--all-inputs',action='store_true')
    a=ap.parse_args()
    work=a.work.resolve()
    work.mkdir(parents=True,exist_ok=False)
    os.chdir(work)
    run(sys.executable,OLD/'prepare.py')
    Path('kernel.txt').write_bytes(kernel())
    Path('full.txt').write_bytes((OLD/'full.txt').read_bytes())
    # Replay the original scalar basis order without the historical helper
    # named project: the sole call is a scalar coefficient of the fixed
    # extremal tensor. Replace it by its literal metric sum. No cochain
    # or new input is restricted or sent through a projection operator.
    scalar=(OLD/'exactscalar.h').read_text()
    before='QQ s=ir.project(part,a);if(s==0)return;'
    after='''ZZ coefficient=0;
          for(auto&[u,z]:part.lo)if(!(u&bit(a)))
            for(auto&[v,x]:ir.hi)
              coefficient+=ZZ(z)*x*sg(u,a)*metric(u|bit(a),v);
          QQ s=QQ(coefficient)/ir.norm;if(s==0)return;'''
    assert scalar.count(before)==1
    scalar=scalar.replace(before,after)
    before='assert(T.free()==t.copies);'
    after=before+'''
      for(auto&[m,r]:R)for(int j=0;j<t.copies;j++){
        QQ v=0;for(int i=0;i<dim;i++)v+=r[i]*K[i][j];assert(v==0);
      }'''
    assert scalar.count(before)==1
    scalar=scalar.replace(before,after)
    Path('exactscalar.h').write_text(scalar)
    Path('restore.cpp').write_text(RESTORE)
    Path('control.cpp').write_text(CONTROL)
    flags=['g++','-O3','-std=c++17','-I',work,'-I',OLD]
    for src,exe in [(OLD/'mix.cpp','mix'),(work/'restore.cpp','restore'),
                   (HERE/'matter_old_evaluator.cpp','eval-old'),
                   (work/'control.cpp','control')]:
        run(*flags,src,'-lgmpxx','-lgmp','-o',exe)
    control=run('./control',capture_output=True,text=True).stdout.strip()
    assert control.startswith('NATIVE_ADJOINT_TRANSPORT 2704 '),control
    print(control,flush=True)
    plan=run('./eval-old','--plan',capture_output=True,text=True).stdout.strip()
    label,off,ns,ng,height=plan.split()
    labels=[s.split()[0] for s in Path('full.txt').read_text().splitlines()]
    assert label in TYPES
    selected=list(TYPES) if a.all_inputs else [label]
    for p in PRIMES:
        Path('seed'+str(p)).mkdir()
    Path('exact').mkdir()
    Path('qx').mkdir()
    inputs={}
    for t in selected:
        for p in PRIMES[:TYPES[t]['count']]:
            i=labels.index(t)
            run('./mix',i,i,p)
        recover(t,TYPES[t])
        run('./restore',t)
        inputs[t]={
            'ghost_sha256':sha256(Path('exact',t).read_bytes()).hexdigest(),
            'scalar_sha256':sha256(Path('qx',t).read_bytes()).hexdigest()}
    actual=run('./eval-old','--top-control',capture_output=True,text=True)
    print(actual.stdout,flush=True)
    assert 'ACTUAL_TOP_CONTROL_OK '+label in actual.stdout
    matter=full_matter_control(work,actual.stdout)
    print('ACTUAL_MATTER_CONTROL '+json.dumps(matter),flush=True)
    receipt={'kernel_sha256':sha256(Path('kernel.txt').read_bytes()).hexdigest(),
             'original_scalar_recipe_sha256':sha256((OLD/'exactscalar.h').read_bytes()).hexdigest(),
             'literal_scalar_recipe_sha256':sha256(Path('exactscalar.h').read_bytes()).hexdigest(),
             'maximal_support_label':label,'plan':plan,
             'inputs':inputs,'adjoint_control':control,'actual_old_control':actual.stdout,'actual_matter_control':matter,
             'scope':'all five old columns; actual top and incident matter controls; no full coupled solve',
             'score_change':0}
    Path('old-evaluation-receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt,indent=2),flush=True)

if __name__=='__main__':
    main()
