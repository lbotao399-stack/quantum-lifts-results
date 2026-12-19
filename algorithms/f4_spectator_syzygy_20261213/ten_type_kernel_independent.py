"""Authenticate, reconstruct and independently check the full output-1006 kernel."""
import sys,gzip,zipfile,json,math,hashlib,numpy as np
from pathlib import Path
from subprocess import run
sys.set_int_max_str_digits(0)
assert len(sys.argv)==3
archive=Path(sys.argv[1]);work=Path(sys.argv[2]);work.mkdir(parents=True,exist_ok=False)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(archive)=='3d5b55a213c0f9d8250f0c886dd669593de3d11186e706f4ce2cfb76a87dd0be'
with zipfile.ZipFile(archive) as z:
    a=z.read('literal-equations.jsonl.gz');rec=json.loads(z.read('receipt.json'))
assert rec['passed'] and rec['output']==[1,0,0,6]
assert hashlib.sha256(a).hexdigest()==rec['equations_sha256']=='cdf513e1528c18d234d1d206cfbff6f8c35fe583656694619d1d92a64135cd45'
rows=[];keys=[]
for x in gzip.decompress(a).splitlines():
    k,ent=json.loads(x);d={i:int(v) for i,v in ent}
    assert len(d)==len(ent) and all(v and 0<=i<1117 for i,v in d.items())
    rows.append(d);keys.append(json.dumps(k))
assert len(rows)==len(set(keys))==569
TYPES=[(37,[-1224,441]),(2,[1]),(44,[-36]),(39,[2916,1467,-10647]),(118,[-216]),(100,[-341355,15645,465885]),(16,[-21]),(51,[-210,-118]),(113,[373171750,-245243460,-139997060]),(5,[-1])]
cols=[];b=0;checks=0
for n,g in TYPES:
    for j in range(n):
        cols.append(b)
        for t in range(1,len(g)):
            for d in rows:assert -g[t]*d.get(b,0)+g[0]*d.get(b+t,0)==0;checks+=1
        b+=len(g)
assert b==1117 and len(cols)==525 and checks==336848
A=[[d.get(j,0) for j in cols] for d in rows]
gs=[math.gcd(*(a[j] for a in A)) or 1 for j in range(len(cols))]
A=[[x//g for x,g in zip(a,gs)] for a in A]
rs=[math.gcd(*a) or 1 for a in A];A=[[x//g for x in a] for a,g in zip(A,rs)]
p=1009;B=np.array([[v%p for v in a] for a in A],dtype=np.int64);ids=np.arange(len(A));r=0;piv=[]
for j in range(525):
    ii=np.flatnonzero(B[r:,j])
    if not len(ii):continue
    i=r+ii[0];B[[i,r]]=B[[r,i]];ids[[i,r]]=ids[[r,i]]
    B[r,j:]=B[r,j:]*pow(int(B[r,j]),-1,p)%p
    B[r+1:,j:]=(B[r+1:,j:]-B[r+1:,j:j+1]*B[r:r+1,j:])%p;piv.append(j);r+=1
assert r==153
with (work/'compact_native.txt').open('w') as f:
    print(len(A),525,r,file=f);print(*ids[:r],file=f);print(*piv,file=f)
    for arow in A:print(*arow,file=f)
m={'columns':cols,'column_gcds':list(map(str,gs)),'row_gcds':list(map(str,rs)),'pivot_rows':ids[:r].tolist(),'pivot_columns':piv}
(work/'native_meta.json').write_text(json.dumps(m))
del A,B
src=Path(__file__).with_name('ten_type_kernel_crt.cpp')
run(['g++','-O3','-std=c++17',str(src),'-lgmpxx','-lgmp','-o',str(work/'native_kernel')],check=True)
run([str(work/'native_kernel'),str(work/'compact_native.txt'),str(work/'native_kernel.txt')],check=True)
free=sorted(set(range(525))-set(piv))
# Independent integer verification in the original coordinate ordering,
# not on the rescaled representative matrix used by the CRT solver.
pr=1048571;B=[[rows[i].get(cols[j],0)%pr for j in piv] for i in m['pivot_rows']];det=1
for k in range(153):
    i=next(i for i in range(k,153) if B[i][k])
    if i!=k:B[i],B[k]=B[k],B[i];det=-det%pr
    v=B[k][k];det=det*v%pr;iv=pow(v,-1,pr)
    for i in range(k+1,153):
        u=B[i][k]*iv%pr
        if u:B[i][k:]=[(a-u*b)%pr for a,b in zip(B[i][k:],B[k][k:])]
assert det==915567
count=0;seen=set();maxdigits=0
with (work/'native_kernel.txt').open() as f:
    assert list(map(int,f.readline().split()))==[569,525,153,372]
    assert list(map(int,f.readline().split()))==piv
    assert list(map(int,f.readline().split()))==free
    for line in f:
        j,d,*nums=map(int,line.split())
        assert j in free and j not in seen and d>0 and len(nums)==153;seen.add(j)
        z=[(cols[j],d,gs[j])]+[(cols[k],v,gs[k]) for k,v in zip(piv,nums) if v]
        scale=math.lcm(*(g//math.gcd(g,v) for _,v,g in z));vec={c:v*scale//g for c,v,g in z}
        assert vec[cols[j]] and all(c not in vec for c in (cols[k] for k in free if k!=j))
        for row in rows:assert sum(row.get(c,0)*v for c,v in vec.items())==0;count+=1
        maxdigits=max(maxdigits,max(len(str(abs(v))) for v in vec.values()))
assert seen==set(free) and count==211668
b=0;ghost=0;ghostchecks=0
for n,g in TYPES:
    for j in range(n):
        for t in range(1,len(g)):
            for row in rows:assert -g[t]*row.get(b,0)+g[0]*row.get(b+t,0)==0;ghostchecks+=1
            ghost+=1
        b+=len(g)
assert b==1117 and ghost==592 and ghostchecks==336848
receipt={'passed':True,'original_variables':1117,'literal_selected_rows':569,'literal_original_rows':2163,'exact_original_minor_prime':pr,'exact_original_minor_residue':det,'complete_basis_directions':372+ghost,'cross_type_directions':372,'ghost_directions':ghost,'all_original_coordinate_residuals':count+ghostchecks,'cross_type_residuals':count,'ghost_residuals':ghostchecks,'maximum_lifted_coefficient_decimal_digits':maxdigits,'equations_sha256':hashlib.sha256(a).hexdigest(),'basis_sha256':sha(work/'native_kernel.txt'),'meta_sha256':sha(work/'native_meta.json'),'scope':'Full homogeneous kernel of fixed output 1006, not global matter/compatibility or a differential rank','score_credit':0}
assert receipt['basis_sha256']=='88e32efa1c1c12d3d704df671687c183460c538d001229e1cb51ac43358b0984'
assert receipt['meta_sha256']=='f25ad4694124ada2e3cb4b30dcd817f2f16dc29729d0f3216ab6249733a90476'
print(json.dumps(receipt,indent=2));(work/'native_replay_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
