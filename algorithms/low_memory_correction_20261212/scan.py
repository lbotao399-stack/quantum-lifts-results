import sp_environment
import su_trace_adapter_v1 as ta
import su_quantum_integer_v1 as tq
import json,time,hashlib,pickle,itertools,math,os,sys
from functools import lru_cache
from pathlib import Path
from collections import Counter, defaultdict
from fortuity.full.letters import is_ferm, Q_letter, letters_up_to
from fortuity.full.evalg import Frame
from fractions import Fraction
P=1000033
rt=sp_environment.HERE
root=rt.parents[2]
mf=json.loads((root/'SOURCE_MANIFEST.json').read_text())
plans=[json.loads((rt/f'su3_{k}_profiles_v1.json').read_text()) for k in ['correction','second_correction','second_quantum']]
iv=json.loads(Path('data/N4_SU3_j30_independent_residuals_20261118.json').read_text())
@lru_cache(None)
def words(kind,i):
 p=f'second_basis/shard0/sources{i:02}/independent_seeds.pkl' if kind=='second_Q0' else f'first_basis/profile{i:02}/independent_seeds.pkl'
 raw=(root/p).read_bytes()
 assert mf[p]==hashlib.sha256(raw).hexdigest()
 return pickle.loads(raw)
@lru_cache(None)
def shape(w):
 return tuple(sorted(Counter((len(s),a+b) for cyc in w for a,b,s in cyc).items()))
@lru_cache(None)
def spc(cyc):
 p=tuple((len(s),a+b) for a,b,s in cyc)
 return min(p[i:]+p[:i] for i in range(len(p)))
def arrange(w):
 return tuple(sorted(spc(c) for c in w))
@lru_cache(None)
def allspec(profile,q):
 total=1
 for kind,n in profile:
  total*=math.factorial(n)
 return total
def spec(profile,q):
 data=Counter({(0,0,0,0,0):1})
 for (s,d),count in profile:
  slots=[(i,d-i)+tuple(int(v in vset) for v in range(3)) for i in range(d+1) for vset in itertools.combinations(range(3),s)]
  for _ in range(count):
   new=Counter()
   for k,c in data.items():
    for sl in slots:
     t=tuple(i+j for i,j in zip(k,sl))
     new[t]+=c
   data=new
 n1,n2,*a=q
 rank=0
 for o in (0,1):
  for pm in [(0,1,2),(1,2,0),(2,0,1),(0,2,1),(1,0,2),(2,1,0)]:
   sign=(1 if pm[1]==(pm[0]+1)%3 else -1)*(-1)**o
   k=(n1+o,n2-o)+tuple(a[i]-i+pm[i] for i in range(3));rank+=sign*data[k]
 return data[q],rank
def register(order,t,skip=1):
 raw=next(a for a in iv["targets"] if a["equation"]==order and a["target"]==t)
 p=plans[order-1]
 out=tuple((tuple(k),n) for k,n in p['targets'][t]['profile'])
 n,rank=spec(out,tuple(p['mu']))
 width=raw['matrices'][0][4]
 begin=time.process_time()
 records=defaultdict(set)
 terms=0
 cols=0
 for kind,i,_,x,w,h in raw['matrices']:
  assert w==width
  seeds=words(kind,i)
  for j in range(0,x,skip):
   expr=ta.parity_project({seeds[j]:1},-1)
   img=tq.act(expr,1,3) if kind=='second_Q1' else ta.differential(expr)
   for word,v in img.items():
    if shape(word)==out:
     terms+=1;records[arrange(word)].add(word)
   cols+=1
 print('ord,t',order,t,'dimension',cols,width,'raw,rank',n,rank,'terms',terms,'uniq',sum(map(len,records.values())),'shapes',len(records),'cost entries',len(records)*n*width,'cpu',round(time.process_time()-begin,2),flush=True)
if __name__=='__main__':
 if len(sys.argv)>1:register(*map(int,sys.argv[1:]))
 else:
  for order,p in enumerate(plans[:2],1):
   for t in p['targets']:
    shp=tuple((tuple(k),n) for k,n in t['profile']);print(order,t['index'],t['dimension'],spec(shp,tuple(p['mu'])))
