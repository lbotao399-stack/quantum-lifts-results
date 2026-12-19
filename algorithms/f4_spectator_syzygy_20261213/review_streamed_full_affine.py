"""Full affine audit, streaming literal rows. No cochain coordinate removed."""
import argparse, json, math, subprocess, sys, tempfile
from fractions import Fraction as F
from pathlib import Path
sys.set_int_max_str_digits(0)

def scan(path, wanted, chunk=1<<20):
    # Decode one top-level array member at a time, including skipped arrays.
    dec=json.JSONDecoder()
    with path.open(encoding='utf8') as src:
        buf=''; pos=0; eof=False
        def more():
            nonlocal buf,pos,eof
            s=src.read(chunk)
            buf=buf[pos:]+s;pos=0;eof=not s
        def peek():
            nonlocal pos
            while True:
                while pos<len(buf) and buf[pos].isspace():pos+=1
                if pos<len(buf):return buf[pos]
                if eof:return ''
                more()
        def take(c):
            nonlocal pos
            assert peek()==c
            pos+=1
        def val():
            nonlocal pos
            assert peek()
            while True:
                try:v,end=dec.raw_decode(buf,pos)
                except json.JSONDecodeError:
                    if eof:raise
                    more();continue
                # A number at the chunk boundary may have more digits.
                if end==len(buf) and not eof:
                    more();continue
                if end<len(buf) and buf[end] not in ',]} \t\r\n:':
                    if eof:raise ValueError('bad delimiter')
                    more();continue
                pos=end
                return v
        take('{'); seen=set()
        while peek()!='}':
            key=val();assert isinstance(key,str) and key not in seen
            seen.add(key);take(':')
            if peek()=='[':
                take('[');i=0
                while peek()!=']':
                    v=val()
                    if key in wanted:yield key,i,v
                    i+=1
                    if peek()==']':break
                    take(',');assert peek()!=']'
                take(']')
                if key in wanted:yield key,-1,i
            else:
                v=val()
                if key in wanted:yield key,None,v
            if peek()=='}':break
            take(',');assert peek()!='}'
        take('}');assert not peek()
        assert wanted<=seen, wanted-seen

def small_rank(rows):
    piv={}
    for row in rows:
        row=list(map(F,row))
        for j in sorted(piv):
            c=row[j]
            if c:row=[x-c*y for x,y in zip(row,piv[j])]
        j=next((j for j,x in enumerate(row) if x),None)
        if j is not None:
            c=row[j];piv[j]=[x/c for x in row]
    return len(piv)

def sparse(v,n):
    r={}
    for j,x in v:
        assert type(j) is int and 0<=j<n and j not in r
        r[j]=F(x)
    return r

def check(path,exe,work,chunk=1<<20):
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
    with f.open() as inp:
        result=subprocess.run([str(exe)],stdin=inp,stdout=subprocess.PIPE,text=True,check=True)
    rank,rows,updates=map(int,result.stdout.splitlines()[0].split())
    assert rows==nr and rank==n+5-len(free)==a['augmented_rank']
    return dict(terminal=a['terminal'],ghost=a['ghost'],coordinates=n,rows=nr,
                rank=rank,left_rank=a['left_rank'],old_rank=old_rank,
                constraints=[[str(x) for x in r] for r in constraints],
                exact_residual_checks=checks,prime=p,rank_updates=updates,
                score_credit=0)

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
        result=check(path,exe,work,chunk)
        assert result['rank']==3 and result['old_rank']==4 and result['exact_residual_checks']==15
    a['original_rows'][1][0][1]='2'
    path.write_text(json.dumps(a))
    try:check(path,exe,work,19)
    except AssertionError:pass
    else:raise AssertionError('corrupt witness accepted')
    print('STREAMING_AFFINE_CONTROL_PASS',flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('receipt',nargs='?',type=Path);p.add_argument('output',nargs='?',type=Path)
    p.add_argument('--control',action='store_true');args=p.parse_args()
    with tempfile.TemporaryDirectory() as d:
        work=Path(d);exe=work/'rank'
        subprocess.run(['g++','-std=c++17','-O3',str(Path(__file__).with_name('ward_incidence_kernel.cpp')),'-o',str(exe)],check=True)
        if args.control:control(exe,work)
        else:
            assert args.receipt and args.output
            r=check(args.receipt,exe,work)
            args.output.write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
if __name__=='__main__':main()
