"""Exact independent archive and spin-exchange check of both native inputs.

Optional table directory is a completed shared weight batch; never accept
its existence as a full affine membership certificate.
"""
import argparse,hashlib,zipfile
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
PINS=[
 (17125106720,'0e657f5aa991139ac44d6a58ba5566b9b7ae4419d2d24190aadb7168d4c72046',
  'c8e7a3243e8e2283df669e4b41deb9cab336fb7293a2b52c9a5725c1c9b75c13',96052),
 (17150291447,'76addd7f9777167377a9df2979d740235a5986020b1160d003af68d290752b62',
  '4a8f2bb99b770be92b518d3dc9b72fe23906db26d8becb20ac8923e62c710cfe',98864)]
def sha(data):return hashlib.sha256(data).hexdigest()
def check(p,record):
    aid,archive,input_sha,n=record
    assert sha(p.read_bytes())==archive
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        x=z.read('factor-checkpoints/input.txt')
        assert sha(x)==input_sha==z.read('factor-checkpoints/input.sha256').decode().strip()
    lines=x.decode().splitlines();assert int(lines[0])==n and len(lines)==n+3352
    t={}
    for line in lines[1:n+1]:
        a,b,c=line.split();k=int(a),int(b);v=F(c)
        assert k not in t and v and all(0<=m<1<<52 and m.bit_count()==4 for m in k)
        t[k]=v
    for (a,b),v in t.items():assert t.get((b,a),0)==v
    assert sum(a==b for a,b in t)==72
    assert Counter(x.split()[0] for x in lines[n+1:])=={'F':3270,'M':81}
    print('EXACT_NATIVE_EXCHANGE',aid,n,72)
    return n
def check_table(p):
    from weight_block_ghost_restart import table
    t=table(p)
    for i,v in t.items():assert t[52*(i%52)+i//52]==v
    return sum(len(v) for v in t.values())
def main():
    p=argparse.ArgumentParser();p.add_argument('old0',type=Path);p.add_argument('old1',type=Path)
    p.add_argument('--tables',type=Path);a=p.parse_args()
    n=check(a.old0,PINS[0])+check(a.old1,PINS[1]);assert n==194916
    if a.tables:
        assert sum(check_table(a.tables/('ghost-'+str(c)+'.txt')) for c in (0,1))==256
        print('EXACT_NATIVE_TERMINAL_EXCHANGE',256)
if __name__=='__main__':main()
