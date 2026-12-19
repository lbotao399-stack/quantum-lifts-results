"""Disjoint terminal-pair restart of authenticated failed 0006 contributions.
Every part retains all 3351 literal queries and all five old coefficients.
Only the complete disjoint sum can be admitted as a completed block.
"""
import argparse,json,os,random,subprocess,sys
from fractions import Fraction as F
from pathlib import Path
from shutil import copytree
import resume_batch_0006 as base

LABEL=os.environ['F4_TARGET_BLOCK']
FAILURES={
    (0,'0004'):'eb519e00eb21d2f0ed59ac8780d8771740cf64330b4a21ac8726b9d01480509a',
    (1,'0004'):'470210f6a3980c7b9f87f2274c7b3a01ba1024a8fe813a4fcc5337e40dc75356',
    (0,'0013'):'8010988c333aaef7bb110965ebff844c6310223f068adb31d5a8bfd66e4a4cef',
    (0,'0022'):'bf08df16685b9b58d33114a98b80f76dbeb3960ec94853105635f9c134e044c4',
    (1,'0013'):'3f698eedc129eb141aa63dd4b7a249579844dfa25d2f8873db745f445458a69b',
    (1,'0022'):'aa50556a5c459b225e8c67632facc8e7c96c99635a506eccd4ecfea6e27af15c',
}
TIMEOUT_SHA=FAILURES[base.COLUMN,LABEL]
COUNT={'0004':7,'0013':8,'0022':7}[LABEL]
PARTS=(COUNT+1)//2
assert base.terminals()[LABEL]==COUNT and PARTS==4
def replace_once(source,old,new):
    assert source.count(old)==1,old
    return source.replace(old,new)

def partition_source(source):
    # All terminal pairs are enumerated before partitioning; the original
    # positive-root support closure is then computed for the selected sum.
    source=replace_once(source,
      'for(int a=0;a<52;a++)for(int c=0;c<52;c++)if(lambda+w[a]+w[c]==b.label)add(a,c);',
      '''assert(str(b.label)=="TARGET_LABEL" && str(lambda)=="0006");
 const char* raw=getenv("F4_TERMINAL_PART");assert(raw);
 char* end=nullptr;long part=strtol(raw,&end,10);
 assert(end && *end==0 && part>=0 && part<TARGET_PARTS);
 vector<int> all_terminal,selected_terminal;
 array<bool,2704> chosen{};
 for(int a=0;a<52;a++)for(int c=0;c<52;c++)if(lambda+w[a]+w[c]==b.label)
     all_terminal.push_back(52*a+c);
 assert(all_terminal.size()==TARGET_COUNT);
 for(size_t k=0;k<all_terminal.size();k++)if(k%TARGET_PARTS==size_t(part)){
     int i=all_terminal[k];chosen[i]=true;selected_terminal.push_back(i);
     add(i/52,i%52);
 }
 assert(selected_terminal.size()==(TARGET_COUNT+TARGET_PARTS-1-size_t(part))/TARGET_PARTS);
 cerr<<"TERMINAL_ALL";for(int i:all_terminal)cerr<<" "<<i;cerr<<"\\n";
 cerr<<"TERMINAL_SELECTED "<<part;for(int i:selected_terminal)cerr<<" "<<i;cerr<<"\\n";''')
    source=replace_once(source,
      'assert(lambda+w[a]+w[c]!=b.label);',
      'assert(!chosen[52*a+c]);')
    source=replace_once(source,
      'if(delta==W{}){node.terminal=true;continue;}',
      'if(delta==W{}){assert(chosen[i]);node.terminal=true;continue;}')
    source=replace_once(source,
      'current_block=&block;support(block);',
      'if(str(block.label)!="TARGET_LABEL")continue;current_block=&block;support(block);')
    return source.replace('TARGET_LABEL',LABEL).replace('TARGET_PARTS',str(PARTS)).replace('TARGET_COUNT',str(COUNT))

def control():
    assert base.terminals()[LABEL]==COUNT
    rng=random.Random(12182026);checks=0
    for _ in range(64):
        n=70
        terminal=[[F(rng.randrange(-17,18),rng.randrange(1,9)) for _ in range(5)] for i in range(COUNT)]
        edges={i:[(rng.randrange(i+1,n),F(rng.randrange(-9,10),rng.randrange(1,8))) for j in range(12)] for i in range(n-COUNT)}
        # Reverse exact recurrence once per disjoint terminal sum.
        result=[[F(0)]*5 for i in range(n-COUNT)]
        for part in range(PARTS):
            vals=[[F(0)]*5 for i in range(n)]
            for i in range(COUNT):
                if i%PARTS==part:vals[n-COUNT+i]=terminal[i][:]
            for i in range(n-COUNT-1,-1,-1):
                vals[i]=[sum(c*vals[j][k] for j,c in edges[i]) for k in range(5)]
                for k in range(5):result[i][k]+=vals[i][k]
        # Independent forward propagation from every source.
        for start in range(n-COUNT):
            coeff=[F(0)]*n;coeff[start]=F(1)
            for i in range(start,n-COUNT):
                for j,c in edges[i]:coeff[j]+=coeff[i]*c
            expected=[sum(coeff[n-COUNT+i]*terminal[i][k] for i in range(COUNT)) for k in range(5)]
            assert result[start]==expected
            checks+=5
    print('TERMINAL_PARTITION_EXACT_CONTROL',checks,flush=True)

def shard(args):
    import ACTUAL_TYPE_MATTER as m
    from rebuild import TYPES
    assert 0<=args.part<PARTS and base.terminals()[LABEL]==COUNT
    inp,_,_=base.read_failed(args.failed)
    assert base.sha(args.timeout.read_bytes())==TIMEOUT_SHA
    import zipfile
    with zipfile.ZipFile(args.timeout) as z:
        assert not any(n.endswith('shard.json') for n in z.namelist())
        assert z.read('input.sha256').decode().strip()==base.INPUT_SHA
    packet=args.packet.resolve();work=args.work.resolve();out=args.out.resolve()
    work.mkdir(parents=True,exist_ok=False);out.mkdir(parents=True,exist_ok=False)
    prior=json.loads((packet/'old-evaluation-receipt.json').read_text())
    olddata=m.kernel()
    assert base.sha(olddata)==prior['kernel_sha256']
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
    source=partition_source((m.HERE/'matter_factor_evaluator_batch.cpp').read_text())
    (work/'shard.cpp').write_text(source)
    subprocess.run(['g++','-O3','-std=c++17','-I',str(m.OLD),'-I',str(m.HERE),'shard.cpp','-lgmpxx','-lgmp','-o','eval-old'],check=True)
    env=dict(os.environ,F4_CHECKPOINT_DIR=str(out),F4_TERMINAL_PART=str(args.part))
    (out/'input.sha256').write_text(base.INPUT_SHA+'\n')
    with (out/'stdout.txt').open('wb') as stdout,(out/'stderr.txt').open('wb') as stderr:
        subprocess.run(['./eval-old','--factor'],input=inp,stdout=stdout,stderr=stderr,env=env,check=True)
    block=out/('block-'+LABEL+'.txt')
    partial=out/('terminal-'+LABEL+'.txt')
    block.rename(partial)
    data=partial.read_bytes()
    assert base.rows(data,LABEL)==base.rows((out/'stdout.txt').read_bytes())
    log=(out/'stderr.txt').read_text().splitlines()
    all_ids=[list(map(int,l.split()[1:])) for l in log if l.startswith('TERMINAL_ALL ')]
    selected=[list(map(int,l.split()[1:])) for l in log if l.startswith('TERMINAL_SELECTED ')]
    assert len(all_ids)==len(selected)==1
    ids=all_ids[0];part,*sel=selected[0]
    assert ids==sorted(set(ids)) and len(ids)==COUNT and all(0<=x<2704 for x in ids)
    assert part==args.part and sel==ids[part::PARTS]
    assert len([l for l in log if l.startswith('BLOCK_COMPLETE '+LABEL+' ')])==1
    receipt=dict(column=base.COLUMN,label=LABEL,part=part,all_terminal_ids=ids,selected_terminal_ids=sel,active=active,
      input_sha256=base.INPUT_SHA,source_sha256=base.sha(source.encode()),
      partial_sha256=base.sha(data),exact_sum_checks=16755)
    (out/'terminal-shard.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt),flush=True)

def combine(directory,output):
    parts={};ids=None;source_hash=None;logs=[]
    output.mkdir(parents=True,exist_ok=False)
    for p in sorted(directory.rglob('terminal-shard.json')):
        rec=json.loads(p.read_text());part=rec['part']
        assert rec['column']==base.COLUMN and rec['label']==LABEL and rec['exact_sum_checks']==16755
        assert 0<=part<PARTS and part not in parts
        assert rec['active']==base.LABELS and rec['input_sha256']==base.INPUT_SHA
        assert (p.parent/'input.sha256').read_text().strip()==base.INPUT_SHA
        if ids is None:ids=rec['all_terminal_ids'];source_hash=rec['source_sha256']
        assert rec['all_terminal_ids']==ids and rec['source_sha256']==source_hash
        assert ids==sorted(set(ids)) and len(ids)==base.terminals()[LABEL]==COUNT
        assert rec['selected_terminal_ids']==ids[part::PARTS]
        data=(p.parent/('terminal-'+LABEL+'.txt')).read_bytes()
        assert base.sha(data)==rec['partial_sha256']
        vals=base.rows(data,LABEL)
        assert vals==base.rows((p.parent/'stdout.txt').read_bytes())
        log=(p.parent/'stderr.txt').read_text()
        assert [list(map(int,l.split()[1:])) for l in log.splitlines() if l.startswith('TERMINAL_ALL ')]==[ids]
        assert [list(map(int,l.split()[1:])) for l in log.splitlines() if l.startswith('TERMINAL_SELECTED ')]==[[part]+ids[part::PARTS]]
        parts[part]=vals;logs.append(log)
    assert set(parts)==set(range(PARTS))
    assert sorted(i for part in parts for i in ids[part::PARTS])==ids
    total=[tuple(sum(parts[p][i][j] for p in sorted(parts)) for j in range(5)) for i in range(3351)]
    # Independent integer-cleared-denominator sum, opposite order.
    from math import lcm
    for i,row in enumerate(total):
        for j,value in enumerate(row):
            v=[parts[p][i][j] for p in reversed(sorted(parts))]
            d=lcm(*(x.denominator for x in v))
            assert sum(x.numerator*(d//x.denominator) for x in v)*value.denominator==value.numerator*d
    raw=(''.join(' '.join(map(str,row))+'\n' for row in total)).encode()
    block=(LABEL+' 3351\n').encode()+raw
    (output/('block-'+LABEL+'.txt')).write_bytes(block)
    (output/'stdout.txt').write_bytes(raw)
    # Each partial evaluator reports completion of its own contribution.
    # Preserve all eleven original records under a distinct tag, then emit
    # one aggregate completion only AFTER the full disjoint rational sum.
    # The downstream literal verifier must still require unique full blocks.
    partial_records=[line for log in logs for line in log.splitlines()
                     if line.startswith('BLOCK_COMPLETE ')]
    assert len(partial_records)==PARTS
    assert all(line.split()[1:3]==[LABEL,'3351'] for line in partial_records)
    combined_log=''.join(logs)
    combined_log=combined_log.replace('BLOCK_COMPLETE '+LABEL+' ',
                                     'TERMINAL_PART_BLOCK_COMPLETE '+LABEL+' ')
    combined_log+=f'BLOCK_COMPLETE {LABEL} 3351 TERMINAL_PARTS {PARTS} SHA256 {base.sha(block)}\n'
    assert [line for line in combined_log.splitlines() if line.startswith('BLOCK_COMPLETE ')]==[
        f'BLOCK_COMPLETE {LABEL} 3351 TERMINAL_PARTS {PARTS} SHA256 {base.sha(block)}']
    assert [line.removeprefix('TERMINAL_PART_') for line in combined_log.splitlines()
            if line.startswith('TERMINAL_PART_BLOCK_COMPLETE ')]==partial_records
    (output/'stderr.txt').write_text(combined_log)
    (output/'input.sha256').write_text(base.INPUT_SHA+'\n')
    rec=dict(column=base.COLUMN,group=LABEL,selected=[LABEL],active=base.LABELS,input_sha256=base.INPUT_SHA,
        blocks={LABEL:base.sha(block)},source_sha256=source_hash,exact_sum_checks=16755,
        terminal_parts=PARTS,all_terminal_ids=ids,independent_terminal_sum_checks=16755)
    (output/'shard.json').write_text(json.dumps(rec,indent=2)+'\n')
    print(json.dumps(rec),flush=True)

def main():
    p=argparse.ArgumentParser();s=p.add_subparsers(dest='mode',required=True)
    s.add_parser('control')
    q=s.add_parser('shard')
    for k in ('failed','timeout','packet','work','out'):q.add_argument('--'+k,type=Path,required=True)
    q.add_argument('--part',type=int,required=True)
    q=s.add_parser('combine');q.add_argument('directory',type=Path);q.add_argument('output',type=Path)
    a=p.parse_args()
    if a.mode=='control':control()
    elif a.mode=='shard':shard(a)
    else:combine(a.directory,a.output)

if __name__=='__main__':main()
