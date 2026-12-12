"""Generate complete unprojected native Q-action polynomials with assigned input indices."""
from scan import *
import struct,gzip
from functools import lru_cache
from collections import OrderedDict
from contextlib import ExitStack
def letter(L):
 a,b,s=L
 return 1+sum(1<<i for i in s)+8*(a+5*b)
@lru_cache(12000)
def encode_trace(cyc):
 return bytes(map(letter,cyc))+b'\0'
def layout(k):
 r={}
 for g in plans[k]['targets']:r[tuple((tuple(key),n) for key,n in g['profile'])]=g['index']
 return r
def residue(c):return c.numerator*pow(int(c.denominator),-1,P)%P
@lru_cache(8192)
def shape_trace(cyc):
 return tuple((len(s),a+b) for a,b,s in cyc)
def generate(k,out):
 prefix='first' if k==0 else 'second_Q0' if k==1 else 'second_Q1'
 if k==2:tq.species_rules=lru_cache(8192)(tq.species_rules)
 order=1 if k==0 else 2
 ids=layout(order-1)
 begin=time.process_time()
 base=28311 if k==1 else 0
 total=0
 rec=struct.Struct('<ii16s')
 for src in plans[k]['sources']:
  i=src['index']
  seed=words(prefix,i)
  assert len(seed)==src['dimension']
  for j,w in enumerate(seed):
   poly=ta.parity_project({w:1},-1)
   act=ta.differential(poly) if k!=2 else tq.act(poly,1,3)
   for terms,c in act.items():
    sig=tuple(sorted(Counter(x for cyc in terms for x in shape_trace(cyc)).items()))
    t=ids.get(sig)
    if t is None:continue
    assert t in src['targets']
    buf=b''.join(map(encode_trace,terms))
    assert len(buf)<=15
    out[order,t].write(rec.pack(base+j,residue(c),buf))
    total+=1
  base+=len(seed)
  print(k,i,base,total,time.process_time()-begin,flush=True)
 assert base==(77639 if k==1 else 28311)
def original():
 raw=Path("algorithms/dual_singlets_20261118/taylor_hooks/su3_bmn_sources/dmk_o330_hw.json.gz").read_bytes()
 assert hashlib.sha256(raw).hexdigest()=="4851566419959aff9d78eb78fcf09c48c84fed4d534fd9a4a1da59651000ebe3"
 letters = [(0,0,(i,)) for i in range(3)]+[(0,0,(1,2)),(0,0,(0,2)),(0,0,(0,1))]
 expr=defaultdict(Fraction)
 for c,tr in json.loads(gzip.decompress(raw))["terms"]:
  w=tuple(tuple(letters[i] for i in t) for t in tr)
  expr[w]+=(-1)**sum(i==4 for t in tr for i in t)*Fraction(c)
 poly=ta.canonical(expr)
 assert len(poly)==6139
 return poly
def source(k,out):
 result=tq.act(original(),k,3)

 ids=layout(k-1)
 rec=struct.Struct('<ii16s')
 name=f'quantum_source/Q{k}.json.gz'
 raw=(root/name).read_bytes()
 assert hashlib.sha256(raw).hexdigest()==mf[name]
 # Entries are from the pinned exact native supercharge on R-007, with sign moved to RHS.
 from json.decoder import JSONDecoder
 dec=JSONDecoder()
 stream=gzip.decompress(raw).decode()
 cursor=stream.index('[[')+1
 cnt=0
 while stream[cursor]=='[':
  (c,poly),cursor=dec.raw_decode(stream,cursor)
  w=tuple(tuple((a,b,tuple(s)) for a,b,s in cyc) for cyc in poly)
  buf=b''.join(map(encode_trace,w))
  assert len(buf)<=15
  t=ids[tuple(sorted(Counter(x for cyc in w for x in shape_trace(cyc)).items()))]
  assert result.pop(w)==Fraction(c)
  out[k,t].write(rec.pack(77639,residue(-Fraction(c)),buf))
  cnt+=1
  if stream[cursor]!=',':break
  cursor+=1
 assert not result
 assert cnt==(213104 if k==1 else 23055)
 print(k,cnt,flush=True)
if __name__=='__main__':
 base=Path('work')
 base.mkdir(exist_ok=True)
 with ExitStack() as stack:
  out={(o,t['index']):stack.enter_context((base/f"{o}-{t['index']}.src").open("wb" if sys.argv[1]=="actions" else "ab")) for o in [1,2] for t in plans[o-1]['targets']}
  if sys.argv[1]=="actions":
   for k in [0,1,2]:generate(k,out)
  else:source(int(sys.argv[1]),out)
