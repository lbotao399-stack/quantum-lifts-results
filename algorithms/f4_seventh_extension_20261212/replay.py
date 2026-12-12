"""Run from the repository. Supply an empty scratch directory as argument."""
from pathlib import Path
from math import isqrt
import os, subprocess, sys
import json
from rebuild import HERE, PRIMES, TYPES
from audit import collect
from read_kernel import kernel

def step(args,stdout=None,stderr=None):
    print(' '.join(map(str,args)),flush=True)
    subprocess.run(args,check=True,stdout=stdout,stderr=stderr)

def chunks(index):
    start=end=index[0]
    for k in index[1:]:
        if k==end+1:
            end=k
        else:
            yield start,end
            start=end=k
    yield start,end

def main(work):
    assert __debug__ and len(PRIMES)==len(set(PRIMES))
    for p in PRIMES+[1000003,1000033]:
        assert 1009<=p<=2**20
        assert all(p%d for d in range(2,isqrt(p)+1))
    work.mkdir(exist_ok=True,parents=True)
    assert not any(work.iterdir()),"use an empty scratch directory"
    os.chdir(work)
    step([sys.executable,HERE/'prepare.py'])
    for name in ['mix','exactx','exacty','resolve','gram_check','highest']:
        step(['g++','-O3','-std=c++17',HERE/(name+'.cpp'),'-lgmpxx','-lgmp','-o',name])
    for name in ['qx','qy','exact']:
        Path(name).mkdir()
    labels=[s.split()[0] for s in (HERE/'full.txt').read_text().splitlines()]
    assert len(labels)==53 and len(set(labels))==53
    for j,p in enumerate(PRIMES):
        index=[i for i,t in enumerate(labels) if j<2 or j<TYPES.get(t,{}).get('count',0)]
        if not index:
            continue
        d=Path('seed'+str(p))
        d.mkdir()
        with open(str(p)+'.txt','w') as f,open(str(p)+'.log','w') as log:
            for a,b in chunks(index):
                step(['./mix',str(a),str(b),str(p)],f,log)
        if j<2:
            assert Path(str(p)+'.txt').read_bytes()==(HERE/'full.txt').read_bytes()
        assert set(q.name for q in d.iterdir())=={labels[i] for i in index}
    Path('full.txt').write_bytes(Path('1048571.txt').read_bytes())
    step([sys.executable,HERE/'rebuild.py'])
    with open('scalar.log','w') as f:
        step(['./exactx'],stderr=f)
    with open('ghost.log','w') as f:
        step(['./exacty','0','52'],stderr=f)
    for name,out in [('resolve','exact_result.txt'),('gram_check','gram_result.txt'),('highest','highest_result.txt')]:
        with open(out,'w') as f,open(name+'.log','w') as log:
            step(['./'+name],f,log)
        print(Path(out).read_text(),flush=True)
    assert Path('kernel.txt').read_bytes()==kernel()
    receipt=collect()
    Path('receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    assert receipt==json.loads((HERE/'receipt.json').read_text())
    print('all exact identities, independent Gram ranks and file digests verified')

if __name__=='__main__':
    if len(sys.argv)!=2:
        raise SystemExit('python3 -B replay.py empty-work-directory')
    main(Path(sys.argv[1]).resolve())
