"""Independent exact additive archive checks, not a Casimir recomputation."""
import hashlib,json,sys,zipfile,math
from pathlib import Path
from fractions import Fraction
from collections import Counter
from itertools import combinations,product
sys.set_int_max_str_digits(0)
sha=lambda b:hashlib.sha256(b).hexdigest()
pins={
17205908516:('0015',0,'0006','1010b2b28987091c250d1d17d61561372acc585f6e2b6e469999848bfa114dfe'),
17205895705:('0015',0,'2004','20572ef87890696c415929135700c26d8ef16a472ece5f14dbe76a36ece5a38c'),
17213616055:('1014',1,'0201','0cdaed8c736d35a35f9d310bb53f796ac28f7ed42b2e8347e61b11c790d663c9'),
17213005341:('1014',0,'2020','414902ba9c5cf300307fac2085ab0ecfce0c9520ca089eca2eb7f978db95d0e8'),
17212991122:('1014',0,'3010','f57a31205190abfac4248402bae43925ee0149cdbab40dcaef9e8d4ca507fc3c'),
17212356680:('1014',1,'zero','5dbb96b4104821ed3abfbe0b7c050bfc78e78a1b46ab81126b929b1430a2baf9'),
17211474617:('1014',0,'2011','f7cd222df18eca06869220f3c8c4bbafde048dba945671d03ce8e9ead32b9918'),
17211403495:('1014',0,'0112','112335bddd8f49af8ea4dacf424d2fb7df8de231f1d90083de67fbcfc9c65aee'),
17210917882:('1014',0,'2003','b62dc5cea019b40767dd9ffc5dbb0dc604b2ad373ebd650cff89ae787470a7d9'),
17207062724:('1014',0,'1111','4a577fae90f3199f8e08acb02d284892c5e023914a611fab9b49726719afb603'),
17206713811:('1014',0,'1102','49a274d117fdbdcaaeaa1b39fe42f677b8bc4ca952fa0ea87396ad2baf29425c'),
17205512759:('0006',0,'zero','87ec8226c3e3bb34bd62a322d8a3fe937f03234e6819fdfd5059aed5a16876c5')}
inputs={('0015',0):'2748d2972c42652c7793b5c3ceceeb1824cf6c84521eb939b690ea857b046367',('1014',0):'5b14074d3146febf98d9c914e254d620db4e61a55ad1a9ae1bd692ac07a115c4',('1014',1):'5d4ddb39420f3d09dfbfe131308032fd1f70f854ae313316e9e81bcd61e7e7d1',('0006',0):'c8e7a3243e8e2283df669e4b41deb9cab336fb7293a2b52c9a5725c1c9b75c13'}
labels='0000 0002 0003 0004 0005 0006 0013 0020 0021 0022 0040 0110 0111 0112 0200 0201 0202 1010 1011 1012 1013 1021 1101 1102 1110 1111 2000 2001 2002 2003 2004 2011 2020 3001 3010'.split()
roots=[tuple(a if j==i else 0 for j in range(4)) for i in range(4) for a in [-2,2]]+[tuple(a if k==i else b if k==j else 0 for k in range(4)) for i,j in combinations(range(4),2) for a,b in product([-2,2],repeat=2)]+list(product([-1,1],repeat=4))
assert len(set(roots))==48
W=roots+[(0,)*4]*4
C=Counter(tuple(x+y for x,y in zip(a,b)) for a,b in product(W,repeat=2));assert sum(C.values())==2704
def eu(s):
 a,b,c,d=map(int,s);return (2*d+2*a+4*b+3*c,2*a+2*b+c,2*b+c,c)
def rows(raw,n,label=None):
 x=raw.decode().splitlines()
 if label is not None:assert x.pop(0)==f'{label} {n}'
 assert len(x)==n
 a=[tuple(map(Fraction,l.split())) for l in x];assert all(len(r)==5 for r in a);return a
out={};seen=set()
for id,(s,j,g,h) in pins.items():
 p=Path(sys.argv[1])/f'github-actions-artifact-{id}.zip';assert sha(p.read_bytes())==h
 with zipfile.ZipFile(p) as z:
  a=json.loads(z.read('shard.json'));n={'0015':3336,'1014':5482,'0006':3351}[s]
  assert a['active']==labels and a['group']==g and a.get('column',0)==j and a['exact_sum_checks']==n*5
  assert a['input_sha256']==inputs[s,j]==z.read('input.sha256').decode().strip()
  assert set(a['selected'])==set(a['blocks'])
  assert set(a['selected'])==({'0200','1010','1011','1101','2000','2001','2002','3001'} if (s,g)==('1014','zero') else {'0020','0021','0040','0110','0111','0200','0201','1010','1011','1021','1101','1110','1111','2000','2001','2011','2020','3001','3010'} if (s,g)==('0006','zero') else {g})
  assert {l.split()[1] for l in z.read('stderr.txt').decode().splitlines() if l.startswith('BLOCK_COMPLETE ')}==set(a['selected'])
  blocks=[]
  for l,bh in a['blocks'].items():
   assert (s,j,l) not in seen;seen.add((s,j,l));raw=z.read('block-'+l+'.txt');assert sha(raw)==bh
   v=rows(raw,n,l)
   if not C[tuple(x-y for x,y in zip(eu(l),eu(s)))]:assert all(not c for r in v for c in r)
   blocks.append(v)
  total=rows(z.read('stdout.txt'),n)
  for i,row in enumerate(total):
   for k,c in enumerate(row):
    terms=[b[i][k] for b in blocks];d=math.lcm(c.denominator,*(x.denominator for x in terms));assert c.numerator*(d//c.denominator)==sum(x.numerator*(d//x.denominator) for x in terms)
  out[id]=dict(label=s,column=j,group=g,archive_sha256=h,block_entries=n*5*len(blocks),exact_sum_checks=n*5,nonzero=sum(bool(c) for r in total for c in r),max_denominator_bits=max(c.denominator.bit_length() for r in total for c in r))
p=Path(sys.argv[1])/'github-actions-artifact-17206987931.zip';assert sha(p.read_bytes())=='44cfebbb6b8a7614e8b6681f64ff8b7c1afcb5065331abad58d0848fe6f816a7'
with zipfile.ZipFile(p) as z:
 assert z.read('input.sha256').decode().strip()==inputs['0006',0]
 assert 'GNU MP: Cannot reallocate memory' in z.read('stderr.txt').decode()
 assert not z.read('stdout.txt') and 'shard.json' not in z.namelist()
print(json.dumps(dict(shards=out,exact_sum_checks=sum(x['exact_sum_checks'] for x in out.values()),block_entries=sum(x['block_entries'] for x in out.values()),failed_artifact=17206987931,score_credit=0),indent=2))
