"""Exact complete 1202 homogeneous matter calculation from reviewed packets."""
import zipfile,gzip,hashlib,json,sys
from pathlib import Path
from sympy import Matrix
p=Path(sys.argv[1])
def load(i,filename,sha):
    z=zipfile.ZipFile(p/f'github-actions-artifact-{i}.zip')
    b=z.read(filename)
    assert hashlib.sha256(b).hexdigest()==sha
    return b
k=load(16887151104,'1202/kernel.txt','de9a210821f92d26817ec6c228890fea0d365a72947329301e8a12d3cf11b8ed')
f=load(16899282643,'matter-seeds.txt.gz','41bf757649cd7178b87d76e5ca33644ec924ffccfb538d0235564c2fd1fd58af')
lines=k.decode().splitlines()
assert lines.pop(0)=='230 29'
K=[list(map(int,l.split())) for l in lines]
assert len(K)==230 and all(len(r)==29 for r in K)
lines=iter(gzip.decompress(f).decode().splitlines())
for l in lines:
    if l.startswith('I 1 2 0 2 '):
        assert l=='I 1 2 0 2 230 29 1'
        break
else:raise ValueError('missing input')
rows=[];labels=[];offset=0
for t in range(53):
    s=next(lines).split();assert s[0]=='S'
    i,c,o,d,n,r=map(int,s[1:]);assert i==t and o==offset
    offset+=c*d
    for _ in range(n):assert next(lines).split()[0]=='C'
    for _ in range(r):
        s=next(lines).split();assert s[0]=='R'
        a,b=map(int,s[1:3]);v=list(map(int,s[3:]));assert len(v)==d
        for j in range(c):
            rows.append([sum(v[h]*K[o+j*d+h][k] for h in range(d)) for k in range(29)])
            labels.append([t,j,a,b])
assert offset==230
assert len(rows)==50 and sum(any(r) for r in rows)==48
assert len(Matrix(rows).nullspace())==0
def mr(p):
    a=[[x%p for x in r] for r in rows];r=0
    for j in range(29):
        i=next((i for i in range(r,len(a)) if a[i][j]),None)
        if i is None:continue
        a[i],a[r]=a[r],a[i]
        v=pow(a[r][j],-1,p);a[r]=[x*v%p for x in a[r]]
        for i in range(r+1,len(a)):
            v=a[i][j];a[i]=[(x-v*y)%p for x,y in zip(a[i],a[r])]
        r+=1
    return r
primes=[1000003,1000033,1000037]
rr=[mr(p) for p in primes];assert rr==[29]*3
receipt={'type':'1202','scalar_coordinates':29,'raw_coordinates':230,
         'literal_factor_rows':50,'nonzero_rows':48,'rank':29,'kernel_dimension':0,
         'primes':primes,'fresh_prime_ranks':rr,'score_credit':0,
         'scope':'complete homogeneous matter restriction, not actual affine membership'}
print(json.dumps(receipt,indent=2))
