"""Additional original-coordinate audit, independently of the rank argument."""
from restore import *
from contextlib import ExitStack
size=2000
def plan():
 stages=[chart(j) for j in range(50)]
 u=np.arange(1,27493,dtype=np.int64)
 _,coeff=solution(stages,z,[np.zeros_like(u),u,(1234567+312318*u+98471*u*u)%(P-1)+1])
 proof=json.loads(Path('../costs/restore.log').read_bytes())["second"]
 assert [digest(v.astype('<u4')) for v in coeff[:,:z]]==[proof['particular'],*proof['shifted_vectors']]
 np.save("tests.npy",coeff)
 with open("tasks","w") as f:
  for j,record in enumerate(ledger()):
   n=record['manifest']['columns']
   o,t,r=keys(j)
   for start in range(r,n,size):print(j,o,t,start,min(n-start,size),file=f)
   print(j,o,t,-1,-1,file=f)
 print(json.dumps(dict(tests=digest(coeff))))
def check(j):
 raw=json.loads(Path("data/N4_SU3_j30_independent_residuals_20261118.json").read_bytes())
 o,t,r=keys(j)
 row=next(entry for entry in raw['targets'] if entry['equation']==o and entry['target']==t)
 n=row['coordinates']
 sources=np.fromfile(B/f'step-{j}.plan',dtype='<i4')[3+r:]
 assert sources[-1]==z
 test=np.load("tests.npy",allow_pickle=False)[:,sources]
 records=[]
 width=[r]+[min(n-i,size) for i in range(r,n,size)]
 files=[B/f'{o}-{t}.values']+[Path(f"suffix-{i}.values") for i in range(r,n,size)]
 with ExitStack() as stk:
  streams=[stk.enter_context(p.open("rb")) for p in files]
  def read(k):
   return np.hstack([np.fromfile(f,'<u4',count=k*w).reshape(k,w) for f,w in zip(streams,width,strict=True)])
  pos=0
  residual=np.zeros((3,n),dtype=np.int64)
  for kind,src,_,count,cols,expected in row['matrices']:
   assert n==cols
   header=io.BytesIO()
   np.lib.format.write_array_header_1_0(header,dict(descr='<u4',fortran_order=False,shape=(count,n)))
   m=hashlib.sha256(header.getvalue())
   for offset in range(0,count,144):
    k=min(144,count-offset)
    a=read(k)
    assert a.max()<P
    m.update(a)
    residual+=test[:,pos:pos+k]@a.astype(np.int64)
    pos+=k
   assert m.hexdigest()==expected,(kind,src,m.hexdigest(),expected)
   records.append(expected)
  rhs=read(1).ravel()
  assert digest(rhs)==row['rhs_sha256']
  assert pos==len(sources)-1 and not any(f.read(1) for f in streams)
  assert not ((residual-rhs)%P).any()
 for p in files[1:]:p.unlink()
 print(json.dumps(dict(stage=j,matrices=len(records),entries=pos*n,coordinates=n,selected_rows=r,
     zero_residuals=residual.size,all_hashes=records,rhs=digest(rhs))))
if __name__=='__main__':
 if len(sys.argv)==1:plan()
 else:check(int(sys.argv[1]))
