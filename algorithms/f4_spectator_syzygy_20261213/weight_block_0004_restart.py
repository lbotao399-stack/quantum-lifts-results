"""Recover both failed old 0004 contributions to the full 0006 columns.

The table is a linear evaluation of the authenticated old covector, not a
restriction of the original equations.  Both target tensors, all terminal
mark pairs, all literal queries and all five old columns are retained.
"""
import argparse,hashlib,importlib,json,os,subprocess,sys,zipfile
from pathlib import Path
from shutil import copytree
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
LABEL='0004'
FAILURE_PINS=[
    'eb519e00eb21d2f0ed59ac8780d8771740cf64330b4a21ac8726b9d01480509a',
    '470210f6a3980c7b9f87f2274c7b3a01ba1024a8fe813a4fcc5337e40dc75356']
def sha(raw):return hashlib.sha256(raw).hexdigest()
def file_sha(p):return sha(p.read_bytes())
def replace_once(text,a,b):
    assert text.count(a)==1,a
    return text.replace(a,b)

def patched_source():
    source=(HERE/'matter_factor_evaluator_batch.cpp').read_text()
    source=replace_once(source,
        'int main(int argc,char**argv){',
        '''#include "weight_block_0004_compressed.h"
int main(int argc,char**argv){
 if(argc==2&&string(argv[1])=="--storage-control"){
   size_t checks=0;
   for(int mode=0;mode<4;mode++){
     VZ v(257);
     ZZ scale=(ZZ(1)<<4096)+31337;
     for(int i=0;i<257;i++){
       if(mode==0||i%11==0)continue;
       v[i]=ZZ(i*i-12345)*(ZZ(1)<<(i%113));
       if(mode==1)v[i]*=scale;
       if(mode==3)v[i]=ZZ(i%2?1:-1);
     }
     weight_block_ghost::write_layer("storage-control.zst",v);
     auto w=weight_block_ghost::read_layer("storage-control.zst",v.size());
     assert(w==v);checks+=v.size();assert(std::filesystem::remove("storage-control.zst"));
   }
   cerr<<"LOSSLESS_LAYER_CONTROL "<<checks<<endl;return 0;
 }
 if(argc==7&&string(argv[1])=="--weight-ghost"){
   weight_block_ghost::run(argv[2],argv[3],argv[4],argv[5],argv[6]);return 0;
 }''')
    source=replace_once(source,
        'current_block=&block;support(block);',
        '''if(const char* sel=getenv("F4_WEIGHT_BLOCK")){
   if(str(block.label)!=sel)continue;
 }
 current_block=&block;support(block);''')
    source=replace_once(source,
        '''    auto& memo=ghost_memo[b.off];
    auto it=memo.find(m);if(it!=memo.end())return it->second;''',
        '''    auto& memo=ghost_memo[b.off];
    auto it=memo.find(m);if(it!=memo.end())return it->second;
    if(const char* table=getenv("F4_WEIGHT_GHOST_TABLE")){
      assert(memo.empty());ifstream f(table);assert(f);
      string tag,lab,lam;size_t ng,count;f>>tag>>lab>>lam>>ng>>count;
      assert(f&&tag=="F4_WEIGHT_GHOST_V1"&&lab==str(b.label)&&lam==str(lambda)&&ng==size_t(b.ng));
      size_t actual=0;
      for(int i=0;i<2704;i++)if(lambda+w[i/52]+w[i%52]==b.label){
        int id;f>>id;assert(f&&id==i);VQ row(ng);
        for(auto& x:row){f>>x;assert(f);}
        assert(memo.emplace(Mark{i/52,i%52},move(row)).second);++actual;
      }
      string extra;assert(!(f>>extra)&&actual==count&&memo.size()==count);
      return memo.at(m);
    }''')
    return source

def load_base(column):
    os.environ['F4_0006_COLUMN']=str(column)
    import resume_batch_0006 as base
    return importlib.reload(base)

def table(path):
    lines=path.read_text().splitlines()
    head=lines[0].split()
    assert head==['F4_WEIGHT_GHOST_V1','0004','0006','1','7']
    rows={}
    for line in lines[1:]:
        i,*v=line.split();i=int(i)
        assert i not in rows and 0<=i<2704 and len(v)==1
        rows[i]=tuple(map(F,v))
    assert len(rows)==7 and list(rows)==sorted(rows)
    return rows

def run(args):
    import ACTUAL_TYPE_MATTER as m
    from rebuild import TYPES
    work=args.work.resolve();out=args.out.resolve();packet=args.packet.resolve()
    work.mkdir(parents=True,exist_ok=False);out.mkdir(parents=True,exist_ok=False)
    inputs=[]
    for column,old,failed in [(0,args.old0,args.failure0),(1,args.old1,args.failure1)]:
        base=load_base(column)
        data,_,_=base.read_failed(old)
        assert file_sha(failed)==FAILURE_PINS[column]
        with zipfile.ZipFile(failed) as z:
            assert not any(n.endswith('shard.json') for n in z.namelist())
            assert z.read('input.sha256').decode().strip()==base.INPUT_SHA
            assert not any(x.startswith('BLOCK_COMPLETE '+LABEL+' ') for x in z.read('stderr.txt').decode().splitlines())
        p=work/('input-'+str(column)+'.txt');p.write_bytes(data)
        inputs.append((p,base.INPUT_SHA,base.ARCHIVE_SHA))
    prior=json.loads((packet/'old-evaluation-receipt.json').read_text())
    olddata=m.kernel()
    assert sha(olddata)==prior['kernel_sha256']
    assert set(prior['inputs'])==set(TYPES)
    for k,pins in prior['inputs'].items():
        assert m.digest(packet/'exact'/k)==pins['ghost_sha256']==TYPES[k]['sha256']
        assert m.digest(packet/'qx'/k)==pins['scalar_sha256']
    full=(m.OLD/'full.txt').read_bytes()
    K=[list(map(F,line.split())) for line in olddata.decode().splitlines()]
    assert len(K)==239 and all(len(row)==5 for row in K)
    active=[];prev=0
    for line in full.decode().splitlines():
        s,ng,ns,end=line.split();ng,ns,end=map(int,(ng,ns,end))
        assert end-prev==ng*ns
        if ng and any(c for row in K[prev:end] for c in row):active.append(s)
        prev=end
    assert prev==239 and active==base.LABELS
    (work/'kernel.txt').write_bytes(olddata);(work/'full.txt').write_bytes(full)
    for k in ('exact','qx'):copytree(packet/k,work/k)
    os.chdir(work)
    subprocess.run([sys.executable,str(m.OLD/'prepare.py')],check=True)
    source=patched_source()
    (work/'weight-batch.cpp').write_text(source)
    header_sha=file_sha(HERE/'weight_block_0004_compressed.h')
    (out/'source-receipt.json').write_text(json.dumps(dict(source_sha256=sha(source.encode()),
        header_sha256=header_sha,mode=args.order,inputs=[i[1] for i in inputs],
        original_archives=[i[2] for i in inputs],failure_archives=FAILURE_PINS),indent=2)+'\n')
    subprocess.run(['g++','-O3','-std=c++17','-I',str(m.OLD),'-I',str(HERE),
        'weight-batch.cpp','-lgmpxx','-lgmp','-o','eval-old'],check=True)
    tables=[out/('ghost-'+str(i)+'.txt') for i in range(2)]
    env=dict(os.environ,F4_WEIGHT_ORDER=args.order)
    with (out/'weight-stderr.txt').open('wb') as log:
        subprocess.run(['./eval-old','--weight-ghost',LABEL,*map(str,[inputs[0][0],inputs[1][0],*tables])],
            env=env,stdout=subprocess.DEVNULL,stderr=log,check=True)
    weight_log=(out/'weight-stderr.txt').read_text()
    assert len([x for x in weight_log.splitlines() if x.startswith('WEIGHT_BATCH_COMPLETE '+LABEL+' '+args.order+' ')])==1
    branches=[x for x in weight_log.splitlines() if x.startswith('WEIGHT_BATCH_BRANCH ')]
    assert branches and [int(x.split()[1]) for x in branches]==list(range(len(branches)))
    assert table(tables[0]).keys()==table(tables[1]).keys()
    for column,(inp,input_sha,_) in enumerate(inputs):
        base=load_base(column);assert input_sha==base.INPUT_SHA==file_sha(inp)
        d=out/str(column);d.mkdir()
        (d/'input.sha256').write_text(input_sha+'\n')
        env=dict(os.environ,F4_WEIGHT_BLOCK=LABEL,F4_WEIGHT_GHOST_TABLE=str(tables[column]),F4_CHECKPOINT_DIR=str(d))
        with inp.open('rb') as src,(d/'stdout.txt').open('wb') as stdout,(d/'stderr.txt').open('wb') as stderr:
            subprocess.run(['./eval-old','--factor'],stdin=src,stdout=stdout,stderr=stderr,env=env,check=True)
        block=d/('block-'+LABEL+'.txt')
        assert set(x.name for x in d.glob('block-*.txt'))=={block.name}
        assert base.rows(block.read_bytes(),LABEL)==base.rows((d/'stdout.txt').read_bytes())
        assert len([x for x in (d/'stderr.txt').read_text().splitlines() if x.startswith('BLOCK_COMPLETE '+LABEL+' ')])==1
        receipt=dict(column=column,group=LABEL,selected=[LABEL],active=active,input_sha256=input_sha,
            blocks={LABEL:file_sha(block)},source_sha256=sha(source.encode()),exact_sum_checks=16755,
            weight_batch_header_sha256=header_sha,weight_batch_mode=args.order,ghost_table_sha256=file_sha(tables[column]))
        (d/'shard.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(weight_log,flush=True)

def compare(args):
    left,right=args.left,args.right
    sources=[json.loads((d/'source-receipt.json').read_text()) for d in (left,right)]
    assert sources[0]['mode']=='left' and sources[1]['mode']=='right'
    assert {k:v for k,v in sources[0].items() if k!='mode'}=={k:v for k,v in sources[1].items() if k!='mode'}
    assert sources[0]['header_sha256']==file_sha(HERE/'weight_block_0004_compressed.h')
    assert sources[0]['source_sha256']==sha(patched_source().encode())
    ntable=nvalues=0;records=[]
    for c in (0,1):
        base=load_base(c)
        ta,tb=(table(d/('ghost-'+str(c)+'.txt')) for d in (left,right))
        assert ta==tb;ntable+=sum(len(v) for v in ta.values())
        rs=[json.loads((d/str(c)/'shard.json').read_text()) for d in (left,right)]
        for d,rec in zip((left,right),rs):
            assert rec['column']==c and rec['group']==LABEL and rec['selected']==[LABEL]
            assert rec['active']==base.LABELS and rec['exact_sum_checks']==16755
            assert rec['input_sha256']==base.INPUT_SHA==(d/str(c)/'input.sha256').read_text().strip()
            assert rec['ghost_table_sha256']==file_sha(d/('ghost-'+str(c)+'.txt'))
            p=d/str(c)/('block-'+LABEL+'.txt');assert rec['blocks']=={LABEL:file_sha(p)}
            assert base.rows(p.read_bytes(),LABEL)==base.rows((d/str(c)/'stdout.txt').read_bytes())
        x,y=(base.rows((d/str(c)/('block-'+LABEL+'.txt')).read_bytes(),LABEL) for d in (left,right))
        assert x==y
        if c==0:
            canonical=(LABEL+' 3351\n'+''.join(' '.join(map(str,row))+'\n' for row in x)).encode()
            assert sha(canonical)=='01c10f1c7d22822a7958aca2707fca0e74b74b208e6628f0486f66f30cd0c307'
        nvalues+=sum(len(v) for v in x)
        records.append(dict(column=c,left=rs[0],right=rs[1]))
    assert ntable==14 and nvalues==33510
    result=dict(passed=True,table_coefficient_comparisons=ntable,all_literal_coefficient_comparisons=nvalues,
        original_native_queries_per_column=3351,old_columns=5,terminal_pairs=7,ghost_copies=1,
        shared_inputs='same full native old seed packet and full input tensors; opposite exact contraction order',
        records=records,independent_completed_column0_checks=16755,score_credit=0)
    args.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)

def main():
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest='mode',required=True)
    q=sub.add_parser('run')
    for k in ('old0','old1','failure0','failure1','packet','work','out'):q.add_argument('--'+k,type=Path,required=True)
    q.add_argument('--order',choices=('left','right'),required=True)
    q=sub.add_parser('compare')
    for k in ('left','right','output'):q.add_argument('--'+k,type=Path,required=True)
    args=p.parse_args()
    if args.mode=='run':run(args)
    else:compare(args)
if __name__=='__main__':main()
