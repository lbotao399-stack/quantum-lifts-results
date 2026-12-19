"""Exact additive restart of failed 0015/0. No native coordinate is removed."""
import argparse, hashlib, json, os, subprocess, sys, zipfile
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from shutil import copytree

sys.set_int_max_str_digits(0)
ARCHIVE_SHA='b4fa6df4f54def67fa30338d01a118d1a8837e1cd46fed487a6cdf13c3ac0747'
INPUT_SHA='2748d2972c42652c7793b5c3ceceeb1824cf6c84521eb939b690ea857b046367'
LABELS='0000 0002 0003 0004 0005 0006 0013 0020 0021 0022 0040 0110 0111 0112 0200 0201 0202 1010 1011 1012 1013 1021 1101 1102 1110 1111 2000 2001 2002 2003 2004 2011 2020 3001 3010'.split()
COMPLETED=set('0000 0002 0003 0004 0005'.split())
def sha(raw): return hashlib.sha256(raw).hexdigest()

def terminals():
    # Independent Euclidean root enumeration; four distinct zero weights.
    roots=[]
    for i in range(4):
        for a in (-2,2):
            roots.append(tuple(a if j==i else 0 for j in range(4)))
    for i,j in combinations(range(4),2):
        for a,b in product((-2,2),repeat=2):
            roots.append(tuple(a if k==i else b if k==j else 0 for k in range(4)))
    roots+=list(product((-1,1),repeat=4))
    assert len(set(roots))==48
    W=roots+[(0,0,0,0)]*4
    counts=Counter(tuple(x+y for x,y in zip(a,b)) for a,b in product(W,repeat=2))
    assert sum(counts.values())==2704
    def eu(s):
        a,b,c,d=map(int,s)
        return (2*d+2*a+4*b+3*c,2*a+2*b+c,2*b+c,c)
    lam=eu('0015')
    return {s:counts[tuple(x-y for x,y in zip(eu(s),lam))] for s in LABELS}

def rows(raw,label=None):
    lines=raw.decode().splitlines()
    if label is not None:
        assert lines.pop(0)==label+' 3336'
    ans=[tuple(map(F,row.split())) for row in lines]
    assert len(ans)==3336 and all(len(row)==5 for row in ans)
    return ans

def add_blocks(blocks):
    total=[[F(0)]*5 for _ in range(3336)]
    for label,raw in sorted(blocks.items()):
        for i,row in enumerate(rows(raw,label)):
            for j,c in enumerate(row):total[i][j]+=c
    return list(map(tuple,total))

def read_failed(path):
    assert sha(path.read_bytes())==ARCHIVE_SHA
    with zipfile.ZipFile(path) as z:
        p='factor-checkpoints/'
        inp=z.read(p+'input.txt')
        assert sha(inp)==INPUT_SHA==z.read(p+'input.sha256').decode().strip()
        lines=inp.decode().splitlines()
        assert int(lines[0])==20396
        assert Counter(x.split()[0] for x in lines[20397:])=={'F':3244,'M':92}
        blocks={s:z.read(p+'block-'+s+'.txt') for s in COMPLETED}
        log=z.read(p+'stderr.txt').decode().split('MARK_SUPPORT 0006 ')[0]
        assert {x.split()[1] for x in log.splitlines() if x.startswith('BLOCK_COMPLETE ')}==COMPLETED
    for s,v in blocks.items():rows(v,s)
    assert all(not any(c for row in rows(blocks[s],s) for c in row) for s in COMPLETED if not terminals()[s])
    return inp,blocks,log

def groups():
    t=terminals()
    zero=sorted(s for s in LABELS if not t[s] and s not in COMPLETED)
    nonzero=sorted(s for s in LABELS if t[s] and s not in COMPLETED)
    assert len(zero)==16 and len(nonzero)==14
    return {'zero':zero,**{s:[s] for s in nonzero}}

def audit(path):
    inp,blocks,_=read_failed(path)
    t=terminals()
    rec={s:dict(sha256=sha(v),nonzero_entries=sum(bool(c) for row in rows(v,s) for c in row),
        nonzero_rows=sum(any(row) for row in rows(v,s)),max_denominator_bits=max(c.denominator.bit_length() for row in rows(v,s) for c in row)) for s,v in sorted(blocks.items())}
    return dict(archive_sha256=ARCHIVE_SHA,input_sha256=INPUT_SHA,queries=3336,old_columns=5,
        terminal_pairs=t,completed=rec,groups=groups(),score_credit=0)

def shard(args):
    import ACTUAL_TYPE_MATTER as m
    from rebuild import TYPES
    inp,_,_=read_failed(args.failed)
    packet=args.packet.resolve(); work=args.work.resolve(); out=args.out.resolve()
    work.mkdir(parents=True,exist_ok=False); out.mkdir(parents=True,exist_ok=False)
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
    active=[]; prev=0
    for line in full.decode().splitlines():
        s,ng,ns,end=line.split(); ng,ns,end=map(int,(ng,ns,end))
        assert end-prev==ng*ns
        if ng and any(c for row in K[prev:end] for c in row):active.append(s)
        prev=end
    assert prev==239 and active==LABELS
    selected=groups()[args.group]
    (work/'kernel.txt').write_bytes(olddata);(work/'full.txt').write_bytes(full)
    for k in ('exact','qx'):copytree(packet/k,work/k)
    os.chdir(work)
    subprocess.run([sys.executable,str(m.OLD/'prepare.py')],check=True)
    # The old evaluator remains unchanged; only its finite additive loop
    # is partitioned. Each selected block evaluates ALL original queries.
    source=(m.HERE/'matter_factor_evaluator_batch.cpp').read_text()
    needle='current_block=&block;support(block);'
    assert source.count(needle)==1
    source=source.replace(needle,'''if(const char* sel=getenv("F4_ADDITIVE_BLOCKS")){
        string s=string(",")+sel+",";
        if(s.find(","+str(block.label)+",")==string::npos)continue;
    }
    current_block=&block;support(block);''')
    (work/'shard.cpp').write_text(source)
    subprocess.run(['g++','-O3','-std=c++17','-I',str(m.OLD),'-I',str(m.HERE),'shard.cpp','-lgmpxx','-lgmp','-o','eval-old'],check=True)
    env=dict(os.environ,F4_CHECKPOINT_DIR=str(out),F4_ADDITIVE_BLOCKS=','.join(selected))
    (out/'input.sha256').write_text(INPUT_SHA+'\n')
    with (out/'stdout.txt').open('wb') as stdout,(out/'stderr.txt').open('wb') as stderr:
        subprocess.run(['./eval-old','--factor'],input=inp,stdout=stdout,stderr=stderr,env=env,check=True)
    blocks={p.stem[6:]:p.read_bytes() for p in out.glob('block-*.txt')}
    assert set(blocks)==set(selected)
    assert rows((out/'stdout.txt').read_bytes())==add_blocks(blocks)
    if args.group=='zero':assert all(not c for v in blocks.values() for row in rows(v,v.decode().split()[0]) for c in row)
    receipt=dict(group=args.group,selected=selected,active=active,input_sha256=INPUT_SHA,
        blocks={k:sha(v) for k,v in blocks.items()},source_sha256=sha(source.encode()),exact_sum_checks=16680)
    (out/'shard.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt),flush=True)

def assemble(args):
    import batch_matter_recovery as batch
    inp,blocks,log=read_failed(args.failed)
    found={}
    for p in args.shards.rglob('shard.json'):
        rec=json.loads(p.read_text()); group=rec['group']
        assert group in groups() and group not in found
        assert rec['active']==LABELS and rec['selected']==groups()[group] and rec['input_sha256']==INPUT_SHA
        assert (p.parent/'input.sha256').read_text().strip()==INPUT_SHA
        subset={s:(p.parent/('block-'+s+'.txt')).read_bytes() for s in groups()[group]}
        assert {s:sha(v) for s,v in subset.items()}==rec['blocks']
        assert rows((p.parent/'stdout.txt').read_bytes())==add_blocks(subset)
        assert not (set(subset)&set(blocks))
        if group=='zero':assert not any(c for s,v in subset.items() for row in rows(v,s) for c in row)
        newlog=(p.parent/'stderr.txt').read_text()
        assert {x.split()[1] for x in newlog.splitlines() if x.startswith('BLOCK_COMPLETE ')}==set(subset)
        log+=newlog
        blocks.update(subset); found[group]=rec
    assert set(found)==set(groups()) and set(blocks)==set(LABELS)
    total=add_blocks(blocks)
    out=(''.join(' '.join(map(str,row))+'\n' for row in total)).encode()
    original=subprocess.run; replayed=0
    def replay(command,*a,**kw):
        nonlocal replayed
        if command==['./eval-old','--factor']:
            # The ordinary producer recomputes every literal factor query
            # and all Ward expansions; accept ONLY the identical full input.
            assert kw['input']==inp
            checkpoint=Path(kw['env']['F4_CHECKPOINT_DIR'])
            for s,v in blocks.items():(checkpoint/('block-'+s+'.txt')).write_bytes(v)
            kw['stdout'].write(out);kw['stderr'].write(log.encode())
            replayed+=1
            return subprocess.CompletedProcess(command,0)
        return original(command,*a,**kw)
    subprocess.run=replay
    sys.argv=[sys.argv[0],'recover','--label','0015','--column','0','--packet',str(args.packet.resolve()),
              '--ghost-cert',str(args.ghost_cert.resolve()),'--cache',str(args.cache.resolve()),'--work',str(args.work.resolve())]
    batch.main()
    assert replayed==1
    print('FULL_SHARD_REPLAY_OK',len(blocks),len(total),5*len(total),flush=True)

def main():
    p=argparse.ArgumentParser(); sub=p.add_subparsers(dest='mode',required=True)
    q=sub.add_parser('audit');q.add_argument('failed',type=Path)
    q=sub.add_parser('shard')
    for k in ('failed','packet','work','out'):q.add_argument('--'+k,type=Path,required=True)
    q.add_argument('--group',choices=groups(),required=True)
    q=sub.add_parser('assemble')
    for k in ('failed','shards','packet','ghost-cert','cache','work'):q.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    if a.mode=='audit':print(json.dumps(audit(a.failed),indent=2))
    elif a.mode=='shard':shard(a)
    else:assemble(a)
if __name__=='__main__':main()
