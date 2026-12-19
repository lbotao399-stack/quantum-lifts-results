"""Independent exact audit of the eleven completed 0015/0,1013 terminal archives."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import json,sys,math
PINS={
0:(17232207163,'07aa7437df8b1f3f83d2521d54fd809c3f44e87a3acc0165e3a1f10b681dd67f'),
1:(17232622776,'33fc2c5b2bbdcf220dd969f3a057d1c93f8c689e472f32ac79304fa132864772'),
2:(17233002210,'ed8808da4e4e6e2f2cc64d0f3c0742f34a226ffbba36edbc7025f9a6691dd5ba'),
3:(17234496506,'5aed25bc0eaebd1a752ce605acaef836b384e089c54bfd95ec2b192719d1e411'),
4:(17238622353,'cf66b212b694a48be66469ed82bd779601bd7ec0486cf3315a42f4c3f8ee719e'),
5:(17242265579,'5c13789c23416bc4d5b206479ca435200a3c120e7373818b1841e534902a79ac'),
6:(17235425670,'d28fea898c3d636969581b9ec02824048a3774dd25a0a45209eaf9af0a966488'),
7:(17243048634,'d46d348984c46b212d6e5ffc419369ec754f3e99009300a8d935100c69c12723'),
8:(17235482200,'17075376ed13a5d4d4dcf00801e5f472fb01e3853d702b271ab74429531d81f2'),
9:(17235226566,'44aaac734c5706a5a00fc0cd4f93db70b6fdf96752e6da309d78af904dc0f263'),
10:(17235178571,'a16d0a4d8f8a925d606e9ad77272e4e3d55a490e9ff983b66f204dc87da69d5f')}
INPUT='2748d2972c42652c7793b5c3ceceeb1824cf6c84521eb939b690ea857b046367'
SOURCE='c839a146885f72dd066282438eb6732b4b0a4067b54f6aa4772efaea40ba4df2'
IDS=[38,90,142,194,518,621,824,976,1342,1443,1594,1798,1976,1977,1978,1979,2055,2098,2209,2303,2559,2609]
LABELS='0000 0002 0003 0004 0005 0006 0013 0020 0021 0022 0040 0110 0111 0112 0200 0201 0202 1010 1011 1012 1013 1021 1101 1102 1110 1111 2000 2001 2002 2003 2004 2011 2020 3001 3010'.split()
def main(directory):
    all_values=[];seen=set();comparisons=0
    for part,(aid,pin) in PINS.items():
        p=directory/f'github-actions-artifact-{aid}.zip'
        assert sha256(p.read_bytes()).hexdigest()==pin
        with ZipFile(p) as z:
            assert set(z.namelist())=={'input.sha256','stderr.txt','stdout.txt','terminal-1013.txt','terminal-shard.json'}
            rec=json.loads(z.read('terminal-shard.json'))
            assert rec['part']==part and rec['active']==LABELS and rec['all_terminal_ids']==IDS
            assert rec['input_sha256']==INPUT==z.read('input.sha256').decode().strip()
            assert rec['source_sha256']==SOURCE
            sel=rec['selected_terminal_ids'];assert sel==IDS[part::11] and not seen.intersection(sel);seen.update(sel)
            raw=z.read('terminal-1013.txt');assert sha256(raw).hexdigest()==rec['partial_sha256']
            head,body=raw.split(b'\n',1);assert head==b'1013 3336'
            a=[list(map(F,l.split())) for l in body.decode().splitlines()]
            b=[list(map(F,l.split())) for l in z.read('stdout.txt').decode().splitlines()]
            assert len(a)==len(b)==3336 and all(len(x)==len(y)==5 for x,y in zip(a,b))
            for x,y in zip(a,b):
                for v,w in zip(x,y):
                    assert v.numerator*w.denominator==w.numerator*v.denominator;comparisons+=1
            all_values.append(a)
            print(part,aid,sel,sum(bool(v) for row in a for v in row),max(v.denominator.bit_length() for row in a for v in row))
    assert len(seen)==22 and set(IDS)==seen
    digest=sha256();sumchecks=0;nonzero=0;complete=[]
    for i in range(3336):
        row=[]
        for j in range(5):
            v=[a[i][j] for a in all_values];s=sum(v,F(0));d=math.lcm(*(x.denominator for x in v))
            assert sum(x.numerator*(d//x.denominator) for x in reversed(v))*s.denominator==s.numerator*d
            row.append(s);sumchecks+=1;nonzero+=bool(s)
        complete.append(row)
        digest.update((' '.join(map(str,row))+'\n').encode())
    from collections import Counter
    path=directory/'github-actions-artifact-17246412376.zip'
    assert sha256(path.read_bytes()).hexdigest()=='cafe415c524ee2e6c9ce0a4be5ac664edf8160a164d463759b32e459b523bb25'
    prefix='recovery/factor-checkpoints/'
    with ZipFile(path) as z:
        assert sha256(z.read(prefix+'input.txt')).hexdigest()==INPUT
        blocks={n[len(prefix+'block-'):-4]:z.read(n) for n in z.namelist() if n.startswith(prefix+'block-')}
        assert set(blocks)==set(LABELS)
        assert sha256(blocks['1013']).hexdigest()=='c8025a5ef3e8f48dab73dfd8abbf13a778852f0f632af95c2bee9e7864619f0f'
        bvals={}
        for label,raw in blocks.items():
            header,body=raw.split(b'\n',1);assert header==f'{label} 3336'.encode()
            v=[list(map(F,line.split())) for line in body.decode().splitlines()]
            assert len(v)==3336 and all(len(row)==5 for row in v)
            bvals[label]=v
        assert complete==bvals['1013']
        out=z.read(prefix+'stdout.txt')
        assert sha256(out).hexdigest()=='212cfb8d9e2295e29c1029bc2666288a70fa92ad77861a9d05ac9bf379cb772e'
        total=[list(map(F,line.split())) for line in out.decode().splitlines()]
        assert len(total)==3336 and all(len(row)==5 for row in total)
        fullchecks=0
        for i in range(3336):
            for j in range(5):
                v=[bvals[k][i][j] for k in reversed(LABELS)];s=total[i][j]
                d=math.lcm(*(x.denominator for x in v))
                assert sum(x.numerator*(d//x.denominator) for x in v)*s.denominator==s.numerator*d
                fullchecks+=1
        log=z.read(prefix+'stderr.txt').decode()
        counts=Counter(line.split()[1] for line in log.splitlines() if line.startswith('BLOCK_COMPLETE '))
        assert counts==Counter({k:11 if k=='1013' else 1 for k in LABELS})
        assert nonzero==10024 and sum(bool(v) for row in total for v in row)==13109
        assert all(v.denominator==1 for row in total for v in row)
    print('COMPLETE EXACT',comparisons,sumchecks,fullchecks,'terminal nonzero',nonzero,'complete nonzero',13109,'raw completion markers',sum(counts.values()))
if __name__=='__main__':main(Path(sys.argv[1]))
