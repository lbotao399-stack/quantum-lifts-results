"""Independent archive review of new native F4 additive contributions, 2026-12-18.
Usage: python -B review_new_shards.py DIRECTORY (pinned Actions ZIPs).
No Casimir recurrence, global affine membership, or score is inferred.
"""
from fractions import Fraction as F
from collections import Counter
from itertools import combinations,product
from pathlib import Path
import hashlib,json,sys,zipfile,math
sys.set_int_max_str_digits(0)
sha=lambda b:hashlib.sha256(b).hexdigest()
labels='0000 0002 0003 0004 0005 0006 0013 0020 0021 0022 0040 0110 0111 0112 0200 0201 0202 1010 1011 1012 1013 1021 1101 1102 1110 1111 2000 2001 2002 2003 2004 2011 2020 3001 3010'.split()
pins={
17204700356:'c7f42d7395956aafada287dc70716162ffd6d1b1205e093f4e8c1e5716667619',17203256716:'f876be4eb189ff5b9b15239cd885e0b01bed74ff45cb4adda437f54b13e46d30',17203076779:'ddf8062a0a79ab28a3c361deead9ede1053e0e832b82a8d063f1abc0b802224e',17201892785:'e7aed6c9f143589bd86ca3b9e23554e2fb2c5681181693c7658dc0aa30beecae',17201728889:'5357b041320c2f9edddcfc72cef018b978fcd3857178dbcedbdb0b9dec1022ae',17201445394:'d8f13e18bcf445cd340536992a1f65b14fb09e0348aafa9d1c7cf9e1387bef66',17201340485:'28dbe94a7468b2472c8cf753e893fd255d504cbf822be4acbe57cfb4980373db',17200750661:'c9d53552f302781f2359c61d7d00e688f162df8da4d22254f3b5d950eefec3cf',17205000039:'6ec0edb8ea919821beef3a41464c381cc9d37ee44a6336b66443db6a6e89552c',17202504837:'349fc2f480811270f28da56c39a1cbb20e0005c333bebf04f2863a55dbdd7804',17201998927:'f2783c8986e0a8b87e7fb5a292058d8709be9e5c725f218843935f7a0caffc09',17200292724:'ee4a33ea6a9d9a14f1400e835dc4b262306536d2466833bd55da3349364c4644',17200176132:'ddb62b60602c526a4a44c873ec2c1f85cea22de83ca47739445ceb58e6e2a75b',17199365543:'760ee731ff231d2d6f9533e361d84c0930355bb0bca97bdb216f1519d61fe9e0',17150291447:'76addd7f9777167377a9df2979d740235a5986020b1160d003af68d290752b62',17126215053:'b1be1952947828f998ddbbc1448c234db3260495130dd32ac4f3feead545c48e',17126140173:'03efb816f6281a79923e73f43ae7f04d19b1f61fcc4e421aaa066d60f475c2a8',17125426503:'1429591c445487f6120b1fcbe1466eb024d9d78c934fdf8404b9cf65622847e6',17125106720:'0e657f5aa991139ac44d6a58ba5566b9b7ae4419d2d24190aadb7168d4c72046'}
failed={17125106720:('0006',0,96052,3270,81),17150291447:('0006',1,98864,3270,81),17125426503:('2004',0,40153,8815,251),17126140173:('2004',1,40149,8815,251),17126215053:('2004',2,40173,8815,251)}
roots=[tuple(a if j==i else 0 for j in range(4)) for i in range(4) for a in [-2,2]]+[tuple(a if k==i else b if k==j else 0 for k in range(4)) for i,j in combinations(range(4),2) for a,b in product([-2,2],repeat=2)]+list(product([-1,1],repeat=4))
assert len(set(roots))==48
W=roots+[(0,)*4]*4
C=Counter(tuple(x+y for x,y in zip(a,b)) for a,b in product(W,repeat=2)); D=Counter(W)
assert sum(C.values())==2704
def eu(s):
 a,b,c,d=map(int,s);return (2*d+2*a+4*b+3*c,2*a+2*b+c,2*b+c,c)
def support(s):
 t={l:C[tuple(x-y for x,y in zip(eu(l),eu(s)))] for l in labels}
 assert t=={l:sum(m*D[tuple(x-y-z for x,y,z in zip(eu(l),eu(s),w))] for w,m in D.items()) for l in labels}
 return t
def parse(raw,n,label=None):
 a=raw.decode().splitlines()
 if label is not None:assert a.pop(0)==f'{label} {n}'
 assert len(a)==n
 v=[tuple(map(F,l.split())) for l in a];assert all(len(r)==5 for r in v)
 return v
out={'failed':{},'shards':{},'support':{s:support(s) for s in ('0006','2004')},'score_credit':0}
for id,h in pins.items():
 path=Path(sys.argv[1])/f'github-actions-artifact-{id}.zip';assert sha(path.read_bytes())==h
 with zipfile.ZipFile(path) as z:
  if id in failed:
   s,j,nt,nf,nm=failed[id];n=nf+nm;p='factor-checkpoints/'
   inp=z.read(p+'input.txt');ih=sha(inp);assert ih==z.read(p+'input.sha256').decode().strip()
   lines=inp.decode().splitlines();assert int(lines[0])==nt and Counter(x.split()[0] for x in lines[nt+1:])=={'F':nf,'M':nm}
   log=z.read(p+'stderr.txt').decode();assert {l.split()[1] for l in log.splitlines() if l.startswith('BLOCK_COMPLETE ')}==set(labels[:3])
   for l in labels[:3]:assert not any(c for r in parse(z.read(p+'block-'+l+'.txt'),n,l) for c in r)
   assert all(not out['support'][s][l] for l in labels[:3])
   out['failed'][id]=dict(label=s,column=j,archive_sha256=h,input_sha256=ih,tensor_terms=nt,F=nf,M=nm,query_sha256=sha('\n'.join(lines[nt+1:]).encode()),complete_zero_entries=3*n*5)
  else:
   rec=json.loads(z.read('shard.json'));n=rec['exact_sum_checks']//5;assert n in (3336,5482) and rec['active']==labels
   s='0015' if n==3336 else '1014';assert rec['input_sha256']==('2748d2972c42652c7793b5c3ceceeb1824cf6c84521eb939b690ea857b046367' if s=='0015' else '5b14074d3146febf98d9c914e254d620db4e61a55ad1a9ae1bd692ac07a115c4')
   assert set(rec['blocks'])==set(rec['selected']);blocks=[]
   for l,bh in rec['blocks'].items():
    b=z.read('block-'+l+'.txt');assert sha(b)==bh;v=parse(b,n,l)
    if not support(s)[l]:assert not any(c for r in v for c in r)
    blocks.append(v)
   v=parse(z.read('stdout.txt'),n)
   for i,row in enumerate(v):
    for k,c in enumerate(row):
     terms=[b[i][k] for b in blocks];d=math.lcm(c.denominator,*(x.denominator for x in terms));assert c.numerator*(d//c.denominator)==sum(x.numerator*(d//x.denominator) for x in terms)
   out['shards'][id]=dict(label=s,group=rec['group'],archive_sha256=h,block_entries=n*5*len(blocks),exact_sum_checks=n*5,nonzero=sum(bool(c) for r in v for c in r),max_denominator_bits=max(c.denominator.bit_length() for r in v for c in r))
for s in ('0006','2004'):assert len({r['query_sha256'] for r in out['failed'].values() if r['label']==s})==1
assert sum(r['exact_sum_checks'] for r in out['shards'].values())==297900
assert sum(r['block_entries'] for r in out['shards'].values())==489770
assert sum(r['complete_zero_entries'] for r in out['failed'].values())==508500
print(json.dumps(out,indent=2))
