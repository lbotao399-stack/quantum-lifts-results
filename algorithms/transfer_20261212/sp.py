from flint import nmod_mat,fmpz_mat
import sys
def parse(n):
 with io.StringIO(n) as f:
  a,b,c,d=map(int,next(f).split())
  dom=[next(f).strip() for i in range(a)]
  def sp(y):
   v=list(map(int,y))
   return dict(zip(v[::2],v[1::2]))
  comb=[sp(next(f).split()) for i in range(b)]
  def read(n):
   out={}
   for _ in range(n):
    k,*y=next(f).split();out[k]=sp(y)
   return out
  return dom,comb,read(c),read(d)
def rows(A,n,mod=1000003):
 M=nmod_mat(len(A),n,mod)
 for i,v in enumerate(A.values()):
  for j,k in v.items():M[i,j]=k
 return M

from math import gcd
from functools import reduce
import json,os,io,hashlib,ctypes
from pathlib import Path
import characters, symbolic_target
from flint import fmpq_mat
here=Path(__file__).resolve().parent
prime=1000003

def piv(m):
    v,r=m.rref()
    j=0
    for i in range(r):
        while not v[i,j]:j+=1
        yield j
        j+=1

def basis(a,n):
    # Thinning in batches only. Every retained row is in the original matrix.
    r=[]
    for k in range(0,len(a),1024):
        batch=r+list(a)[k:k+1024]
        m=rows({x:a[x] for x in batch},n)
        r=[batch[j] for j in piv(m.transpose())]
    m=rows({x:a[x] for x in r},n)
    col=list(piv(m))
    sq=nmod_mat([[a[x].get(j,0) for j in col] for x in r],prime)
    det=int(sq.det())
    assert det and len(col)==len(r)
    return dict(rows=r,columns=col,residue=det,rank=len(r))

def primitive(v):
    d=reduce(gcd,v)
    return [x//d for x in v]

def checker(a,n,minor):
    r=minor['rows'];c=minor['columns']
    assert len(r)==len(set(r))==len(c)==len(set(c))==minor['rank']
    assert min(c)>=0 and max(c)<n
    # Bareiss/Dixon backend checked on the full integer minor.
    z=fmpz_mat([[a[x].get(i,0) for x in r] for i in c])
    assert int(z.det())%prime==minor['residue']!=0

def dot(a,x):
    return sum(x[i]*c for i,c in a.items())
def mix(h,x):
    u={}
    for m,c in zip(h,x):
        for j,v in m.items():u[j]=u.get(j,0)+v*c
    return {j:v for j,v in sorted(u.items()) if v}
def support(v):
    return {x:c for x,c in v.items() if c}

def parent(A,B,r):
    dom,h,_,a=A
    b,g,c,d=B
    t={z:v for z,v in d.items() if z.startswith('t')}
    k=basis(t,len(g))
    assert k['rank']==characters.terminal(r)[0]
    z=basis(d,len(g))
    # The chosen equations plus all high-trace diagonal rows are checked exactly.
    v=fmpz_mat([[d[i].get(j,0) for j in range(len(g))] for i in z['rows']])
    ker,nullity=v.nullspace()
    bound=basis(a,len(h))
    # A primitive certificate needs just one exact separating linear functional.
    rr=bound['rows'];jj=bound['columns']
    L=fmpq_mat([[a[i].get(j,0) for j in jj] for i in rr])
    U=L.inv()
    keys=sorted(c,key=lambda x:(-x.count('.'),x))
    for ix in range(nullity):
        x=primitive([int(ker[j,ix]) for j in range(len(g))])
        if any(dot(u,x) for u in d.values()):continue
        target=fmpq_mat([[dot(c.get(i,{}),x)] for i in rr])
        y=U*target
        for w in keys:
            if w in rr:continue
            q=fmpq_mat([[a.get(w,{}).get(j,0) for j in jj]])
            if dot(c[w],x)==(q*y)[0,0]:continue
            v=q*U
            from math import lcm
            den=lcm(*(int(v[0,j].q) for j in range(len(rr))))
            dual=support(dict(zip(rr+[w],[-int(v[0,j]*den) for j in range(len(rr))]+[den])))
            if any(sum(a.get(i,{}).get(j,0)*m for i,m in dual.items()) for j in range(len(h))):continue
            assert all(dot(a0,x)==0 for a0 in d.values())
            return dict(source_minor=bound,full_differential=k,augmented_lower=z,
                pfaffians={b[j]:n for j,n in mix(g,x).items()},combination=x,dual=dual,
                value=sum(dot(c.get(i,{}),x)*m for i,m in dual.items()))
    raise ValueError('No complete witness yet')

def verifyparent(A,B,r,v):
    dom,h,_,a=A;b,g,c,d=B
    checker(a,len(h),v['source_minor'])
    checker({z:u for z,u in d.items() if z[0]=='t'},len(g),v['full_differential'])
    assert v['full_differential']['rank']==characters.terminal(r)[0]
    checker(d,len(g),v['augmented_lower'])
    dual=v['dual'];x=v['combination']
    assert len(x)==len(g) and x==primitive(x)
    assert all(isinstance(m,int) for m in x+list(dual.values()))
    assert all(w.startswith('t') and (w in c or w in a) for w in dual)
    assert all(dot(y,x)==0 for y in d.values())
    assert all(sum(a.get(i,{}).get(j,0)*m for i,m in dual.items())==0 for j in range(len(h)))
    assert sum(dot(c.get(i,{}),x)*m for i,m in dual.items())==v['value']!=0
    assert {b[j]:n for j,n in mix(g,x).items()}==v['pfaffians']

def cochains(r,inc,e,depth,audit=False):
    lib=ctypes.CDLL(str(here/'libpaths.so'))
    fn=lib.tabulate
    fn.argtypes=[ctypes.c_int]*5
    fn.restype=ctypes.c_char_p
    text=fn(r,inc,e,depth,int(audit))
    dig=hashlib.sha256(text).hexdigest()
    dom,h,c,d=parse(text.decode())
    print('relation domain',inc,e,depth,len(dom),len(h),len(c),len(d),dig,flush=True)
    info=dict(enter=inc,excess=e,depth=depth,sha256=dig,paths=len(dom),highest=len(h),native_rows=len(c),tests=len(d))
    return info,(dom,h,c,d)

def grades(r):
    return dict(group='Sp',rank=r,Y=2*r+3,flavour_first=[2*r-1,2,2,1,1],
      j=4*r+12,diagram=[2*r-1,2,2,2],incoming=[dict(order=1,source=[2*r,3,3,0,0],Y=2*r+3,induced_rank=0)],
      outgoing=[dict(order=i,target=[2*r-1-i,2-i,2-i,i+1,i+1],Y=2*r+4-i,induced_rank=0) for i in (1,2)],
      first_forbidden=[2,3],conclusion='formal all-order survival under the hypotheses in SP.md')

def run(r):
    result=grades(r)
    result['second_target']=symbolic_target.analyze(r)
    m,_,s,_,t=result['second_target'];assert s+t==m
    result['dimensions']=[characters.ideal(r,True),characters.ideal(r,False),characters.terminal(r)]
    emit=[];attempts=[]
    for depth in range(2,r+2):
        A,B=(cochains(r,0,e,depth) for e in (1,2))
        try:
            if basis({k:v for k,v in B[1][3].items() if k[0]=='t'},len(B[1][1]))['rank']==result['dimensions'][2][0]:
                ans=parent(A[1],B[1],r)
                verifyparent(A[1],B[1],r,ans)
                result['parent']=ans
                emit.extend([A[0],B[0]])
                break
        except ValueError as err:print(err,flush=True)
        attempts.append([A[0],B[0]])
        del A,B
    else:raise ValueError('no source')
    del A,B
    for depth in range(2,r+2):
        tmp=[];proof=[]
        for e in (1,2):
            meta,(_,h,c,a)=cochains(r,1,e,depth)
            minor=basis(a,len(h))
            proof.append(minor);tmp.append(meta)
            print('incoming',e,minor['rank'],flush=True)
            del a,h,c
        if sum(t['rank'] for t in proof)==result['dimensions'][0][0]:
            emit.extend(tmp)
            result['incoming_bounds']=proof
            break
        attempts.append([tmp,proof])
    else:raise ValueError('unresolved incoming channel')
    result.update(maps=emit,search_history=attempts)
    return result

def review(r,out):
    from validation import check_domain,confirm_character
    from orientation import check as signed_split
    for k,v in grades(r).items():assert out[k]==v
    assert out['j']==2*sum(out['flavour_first'][:3])+3*sum(out['flavour_first'][3:])
    m,_,s,_,t=out['second_target'];assert s+t==m
    assert out['second_target']==symbolic_target.analyze(r,True)
    assert len(out['maps'])==4
    assert out['dimensions']==[list(t) for t in (characters.ideal(r,True),characters.ideal(r,False),characters.terminal(r))]
    confirm_character(r,out['dimensions'])
    w=[];tests=[]
    for i,meta in enumerate(out['maps']):
        inc,e=i//2,1+i%2
        info,packet=cochains(r,inc,e,meta['depth'],True)
        assert info==meta and meta['depth']>=2
        dom,h,c,a=packet
        tests.append(check_domain(r,inc,e,dom,h))
        if not inc:
            w.append(packet)
            if e==2:
                verifyparent(*w,r,out['parent'])
                w.clear()
        else:checker(a,len(h),out['incoming_bounds'][e-1])
        del packet,dom,h,c,a
    assert len(out['incoming_bounds'])==2
    rr=[t['rank'] for t in out['incoming_bounds']]
    assert sum(rr)==out['dimensions'][0][0]
    p=out['parent']
    return dict(passed=True,signs=signed_split(),character=True,domain_checks=tests,complete_incoming=rr,
        pairing=p['value'],pfaffian_count=len(p['pfaffians']),full_terminal_rank=p['full_differential']['rank'],
        second_target=out["second_target"],all_formal_pages=True,proof='SP.md')
