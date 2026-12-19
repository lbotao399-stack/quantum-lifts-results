"""Independent affine review via two full equation blocks, with exact residuals.
Rank-nullity uses a complete scalar Ward kernel and all five old variables.
No projection, no omitted native equations and no assumed modular rank.
"""
import argparse,gc,json,math,subprocess,sys,tempfile
from fractions import Fraction as F
from pathlib import Path
from review_streamed_full_affine import scan,small_rank,sparse
sys.set_int_max_str_digits(0)

def block_rank(f,exe,work,n,nr,split,p,target):
    assert 0<=target<=n
    ward=work/'ward_rows.txt';kernel=work/'ward_kernel.txt'
    with f.open() as inp,ward.open('w') as out:
        assert list(map(int,inp.readline().split()))==[nr,n+5,0,p]
        out.write(f'{split} {n} {target} {p}\n')
        for i in range(split):
            line=inp.readline();assert line
            out.write(line)
    with ward.open() as inp,kernel.open('w') as out:
        subprocess.run([str(exe)],stdin=inp,stdout=out,check=True)
    with kernel.open() as inp:
        rank,rows,updates=map(int,inp.readline().split())
        assert rank==target and rows==split
    print('INDEPENDENT_WARD_RANK_PASS',rank,rows,flush=True)
    result=subprocess.run([str(work/'block'),str(f),str(kernel),str(split)],
                          text=True,stdout=subprocess.PIPE,check=True)
    values=tuple(map(int,result.stdout.split()))
    assert len(values)==7
    return values

def check(path,exe,work,chunk=1<<20,*,ward_rank,partial=None):
    keys={'status','score_credit','scalar_standard_words','ward_source_counts',
          'literal_matter_rows','basis','row_labels','actual_rhs','all_kernel_witnesses',
          'full_free_coordinates','old_constraints','left_rank','augmented_rank',
          'exact_full_residual_checks','terminal','ghost'}
    a={}; vectors=[]; rhs=[]; sizes={}
    for key,i,v in scan(path,keys,chunk):
        if i is None:a[key]=v
        elif i==-1:sizes[key]=v
        elif key=='all_kernel_witnesses':
            n=a['scalar_standard_words']+5
            row=sparse(v,n);d=math.lcm(*(x.denominator for x in row.values()))
            z=[0]*n
            for j,x in row.items():z[j]=x.numerator*(d//x.denominator)
            vectors.append((z,d))
        elif key=='actual_rhs':
            assert len(v)==5
            rhs.append(tuple(map(F,v)))
        elif key not in ('basis','row_labels'):
            a.setdefault(key,[]).append(v)
    assert a['status']=='complete_exact_type_system' and a['score_credit']==0
    n=a['scalar_standard_words'];nr=sum(x[1] for x in a['ward_source_counts'])+a['literal_matter_rows']
    assert sizes['basis']==n and sizes['row_labels']==nr
    assert len(rhs)==sizes['actual_rhs']==a['literal_matter_rows']
    free=a['full_free_coordinates']
    assert len(set(free))==len(free)==len(vectors)==sizes['all_kernel_witnesses']
    assert all(type(j) is int and 0<=j<n+5 for j in free)
    for i,(v,d) in enumerate(vectors):
        assert all(v[j]==(d if i==k else 0) for k,j in enumerate(free))
    old=[[F(v[n+j],d) for j in range(5)] for v,d in vectors]
    old_rank=small_rank(old)
    constraints=[[F(row.get(str(j),0)) for j in range(5)] for row in a.get('old_constraints',[])]
    assert all(set(row)<=set(map(str,range(5))) for row in a.get('old_constraints',[]))
    assert small_rank(constraints)==len(constraints)==5-old_rank
    assert all(sum(x*y for x,y in zip(r,v))==0 for r in constraints for v in old)
    assert a['left_rank']==a['augmented_rank']-(5-old_rank)
    p=1000037
    f=work/'rows.txt'
    count=0;checks=0;split=nr-len(rhs)
    with f.open('w') as out:
        # target=0 requests rank only, since the nonzero native rank is certified below.
        out.write(f'{nr} {n+5} 0 {p}\n')
        for key,i,v in scan(path,{'original_rows'},chunk):
            if i==-1:
                assert i==-1 and count==v==nr;continue
            assert i==count
            row=sparse(v,n+5)
            if i<split:assert all(j<n for j in row)
            else:assert [row.get(n+j,0) for j in range(5)]==[-4*x for x in rhs[i-split]]
            d=math.lcm(*(x.denominator for x in row.values()))
            assert d%p
            integer=[(j,x.numerator*(d//x.denominator)) for j,x in row.items()]
            for z,_ in vectors:
                assert sum(x*z[j] for j,x in integer)==0
                checks+=1
            mod=[(j,x%p) for j,x in sorted(integer) if x%p]
            out.write(str(len(mod))+' '+' '.join(f'{j} {x}' for j,x in mod)+'\n')
            count+=1
            if count%50000==0:print('STREAMED_NATIVE_ROWS',count,checks,flush=True)
    assert count==nr and checks==a['exact_full_residual_checks']==nr*len(vectors)
    report=dict(status='exact_residuals_only',terminal=a['terminal'],ghost=a['ghost'],
                coordinates=n,rows=nr,claimed_rank=a['augmented_rank'],
                claimed_left_rank=a['left_rank'],old_rank_of_witnesses=old_rank,
                constraints_on_witnesses=[[str(x) for x in r] for r in constraints],
                exact_residual_checks=checks,score_credit=0)
    if partial is not None:partial.write_text(json.dumps(report,indent=2)+'\n')
    print('ALL_ORIGINAL_RESIDUALS_PASS',json.dumps(report),flush=True)
    del rhs,vectors
    gc.collect()
    rank,rows,updates,wr,mr,wchecks,mchecks=block_rank(f,exe,work,n,nr,split,p,ward_rank)
    assert rows==nr and rank==n+5-len(free)==a['augmented_rank']
    assert wr==ward_rank and rank==wr+mr and wchecks==split*(n-wr)
    assert mchecks==(nr-split)*(n-wr+5)
    return dict(status='complete_independent_rank_and_residuals',terminal=a['terminal'],
                ghost=a['ghost'],coordinates=n,rows=nr,rank=rank,
                left_rank=a['left_rank'],old_rank=old_rank,
                constraints=[[str(x) for x in r] for r in constraints],
                exact_residual_checks=checks,prime=p,rank_updates=updates,
                scalar_rank=wr,matter_rank=mr,modular_ward_checks=wchecks,
                modular_matter_coordinates=mchecks,score_credit=0)

def control(exe,work):
    # n=3, old coordinates 3..7. x0=0, x1=4*x3, x2 free,
    # old x4=0. Full rank 3, kernel dimension 5.
    a=dict(status='complete_exact_type_system',score_credit=0,scalar_standard_words=3,
           ward_source_counts=[[0,1]],literal_matter_rows=2,basis=[0,1,2],
           row_labels=['a','b','c'],actual_rhs=[[1,0,0,0,0],[0,1,0,0,0]],
           all_kernel_witnesses=[[[2,'1']],[[1,'4'],[3,'1']],[[5,'1']],[[6,'1']],[[7,'1']]],
           full_free_coordinates=[2,3,5,6,7],old_constraints=[{'1':'1'}],
           left_rank=2,augmented_rank=3,exact_full_residual_checks=15,
           terminal=[0,0,0,0],ghost={'column':0},
           original_rows=[[[0,'1/3']],[[1,'1'],[3,'-4']],[[4,'-4']]])
    path=work/'control.json'
    for chunk in (7,31,1024):
        path.write_text(json.dumps(a,ensure_ascii=False))
        result=check(path,exe,work,chunk,ward_rank=1)
        assert result['rank']==3 and result['old_rank']==4 and result['exact_residual_checks']==15
    a['original_rows'][1][0][1]='2'
    path.write_text(json.dumps(a))
    try:check(path,exe,work,19,ward_rank=1)
    except AssertionError:pass
    else:raise AssertionError('corrupt witness accepted')
    print('STREAMING_AFFINE_CONTROL_PASS',flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('receipt',nargs='?',type=Path);p.add_argument('output',nargs='?',type=Path)
    p.add_argument('--control',action='store_true');p.add_argument('--ward-rank',type=int)
    args=p.parse_args()
    with tempfile.TemporaryDirectory() as d:
        work=Path(d);exe=work/'rank'
        for source,dest in [('ward_incidence_kernel.cpp',exe),('ward_block_rank.cpp',work/'block')]:
            subprocess.run(['g++','-std=c++17','-O3',str(Path(__file__).with_name(source)),'-o',str(dest)],check=True)
        if args.control:control(exe,work)
        else:
            assert args.receipt and args.output and args.ward_rank is not None
            r=check(args.receipt,exe,work,ward_rank=args.ward_rank,
                    partial=args.output.with_suffix('.partial.json'))
            args.output.write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
if __name__=='__main__':main()
