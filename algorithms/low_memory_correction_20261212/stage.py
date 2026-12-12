"""Read only original gauge metadata and signed map incidence. Compare each normalized stage after solving."""
from pathlib import Path
import zipfile,hashlib,json,sys,io,struct,re,os
import numpy as np
from meter import run
B=Path('work')
z=77639
P=1000033
def ledger():
 with zipfile.ZipFile('data/N4_SU3_j30_original_stages_p1000033.zip') as q:
  names=sorted(name for name in q.namelist() if name.startswith(('first/','second/')))
  assert len(names)==50
  return [json.loads(q.read(name)) for name in names]
def keys(j):
 r=ledger()[j]
 return 1+(j>=13),r['manifest']['target'],r['rank']
def info(j):
 order,t,r=keys(j)
 x=ledger()[j];v=x['manifest']['variables'];assert v==(28311 if j<13 else z)
 path=B/f'{order}-{t}'
 with path.with_suffix('.raw').open('rb') as f:
  n,_,_,_,_,_,_,c=struct.unpack('<8i',f.read(32));f.read(n*4)
  ids=np.fromfile(f,dtype='<i4',count=c)
 assert len(set(ids))==c and ids[-1]==z
 pref=B/f'step-{j}'
 pins=pref.with_suffix('.plan')
 pref.with_suffix(".args").write_text(f"{order} {t} {r}\n")
 pins.write_bytes(np.asarray([v,r,*x['pivots'],len(ids),*ids],dtype='<i4').tobytes())
 print(json.dumps(dict(order=order,target=t,rank=r,coordinates=x["manifest"]["columns"],incident=c-1,
                  source=hashlib.file_digest(path.with_suffix('.src').open('rb'),'sha256').hexdigest(),
                  input=hashlib.file_digest(path.with_suffix('.raw').open('rb'),'sha256').hexdigest())))
def chart(j):
 pref=B/f'step-{j}'
 with pref.with_suffix('.idx').open('rb') as f:
  def read():
   n,=struct.unpack('<i',f.read(4));return np.fromfile(f,dtype='<i4',count=n).astype(np.int64)
  piv,cols=read(),read()
 return piv,cols,pref.with_suffix('.chart')
def digest(a):
 f=io.BytesIO();np.save(f,a,allow_pickle=False);return hashlib.sha256(f.getbuffer()).hexdigest()
def verify(j):
 x=ledger()[j]
 piv,cols,f=chart(j); assert list(piv)==x["pivots"] and cols[-1]==z
 cols[-1]=x["manifest"]["variables"]
 assert digest(cols)==x["columns_sha256"],(digest(cols),x["columns_sha256"])
 r,k=len(piv),len(cols)
 h=io.BytesIO()
 np.lib.format.write_array_header_1_0(h,{'descr':'<i4','fortran_order':False,'shape':(r,k)})
 m=hashlib.sha256(h.getvalue())
 if r:
  a=np.memmap(f,dtype='<i4',mode='r',shape=(k,r))
  for offset in range(0,r,96):
   chunk=np.array(a[:,offset:offset+96].T,order='C')
   assert np.abs(chunk).max()<=P//2
   chunk[chunk<0]+=P
   m.update(chunk)
  del a
 assert m.hexdigest()==x["rows_sha256"],(m.hexdigest(),x["rows_sha256"])
 print(json.dumps(dict(stage=j,rank=r,columns=k,columns_sha256=digest(cols),rows_sha256=m.hexdigest(),
             stored_sha256=hashlib.file_digest(f.open("rb"),"sha256").hexdigest())))
if __name__=='__main__':
 mode,j=sys.argv[1:];globals()[mode](int(j))
