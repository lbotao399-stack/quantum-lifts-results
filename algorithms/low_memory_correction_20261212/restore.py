"""Back-substitute in every historical coordinate. Test original independent rows."""
from stage import *
def stream_sum(path,weights,r):
 # Matrix on disk has rows indexed by variables and columns by constraints.
 # The full int64 bound is 77640 * (p-1)^2 < 2^63.
 total=np.zeros((weights.shape[0],r),dtype=np.int64)
 with path.open('rb') as fp:
  for i in range(0,weights.shape[1],384):
   terms=weights[:,i:i+384]
   a=np.fromfile(fp,dtype='<i4',count=r*terms.shape[1]).reshape(terms.shape[1],r)
   assert np.all((-P<a)&(a<P))
   total+=terms@a.astype(np.int64)
  assert not fp.read(1)
 return total%P

def solution(stages,n,parameters):
 coeff=np.zeros((len(parameters),z+1),dtype=np.int64)
 piv=np.concatenate([row[0] for row in stages])
 assert len(set(piv))==len(piv) and (piv>=0).all() and (piv<n).all()
 free=np.setdiff1d(np.arange(n,dtype=np.int64),piv)
 for i,values in enumerate(parameters):
  assert values.shape==free.shape and (values>=0).all() and (values<P).all()
  coeff[i,free]=values
 coeff[:,z]=-1
 for piv,ids,f in reversed(stages):
  assert not coeff[:,piv].any()
  coeff[:,piv]=-stream_sum(f,coeff[:,ids],len(piv))%P
 return free,coeff

def check(ns,n,count,family):
 stages=[chart(j) for j in range(ns)]
 # Two tests use nonzero values for every free coordinate.
 a=np.arange(1,count+1,dtype=np.int64)
 params=[np.zeros_like(a),a,(1234567+312318*a+98471*a*a)%(P-1)+1]
 free,x=solution(stages,n,params)
 solution_path=B/f'{family}_solve_compact'
 solution_path.mkdir(exist_ok=True)
 vectors={'free_variables':free,'particular':x[0,:n].astype('<u4')}
 receipt={}
 for key,out in vectors.items():
  path=solution_path/(key+'.npy')
  np.save(path,out,allow_pickle=False)
  # Read historical arrays only after the computation.
  with zipfile.ZipFile('data/N4_SU3_j30_solution_receipts_20261118.zip') as q:
   data=q.read(f'{family}_solve_compact/{key}.npy')
   assert path.read_bytes()==data
   receipt[key]=hashlib.sha256(data).hexdigest()
 count=0
 for j in range(ns):
  o,t,r=keys(j)
  plan=np.fromfile(B/f'step-{j}.plan',dtype='<i4')
  ids=plan[3+r:]
  assert plan[2+r]==len(ids) and ids[-1]==z
  residual=stream_sum(B/f'{o}-{t}.values',x[:,ids],r)
  assert not residual.any()
  count+=residual.size
 receipt.update(free=len(free),entries=n,tested_zero_residuals=count,
                shifted_vectors=[digest(vec[:n].astype('<u4')) for vec in x[1:]])
 return receipt
if __name__=='__main__':
 print(json.dumps(dict(first=check(13,28311,10308,'first'),second=check(50,z,27492,'second'))))
