"""Recover and check the exact text emitted by all three runs of each solver."""
import argparse
import base64
import hashlib
import json
import lzma
from pathlib import Path

HERE=Path(__file__).resolve().parent
def sha(data):
    return hashlib.sha256(data).hexdigest()

def unpack(group):
    meta=json.loads((HERE/'index.json').read_bytes())[group]
    pieces=[]
    for j,(n,s) in enumerate(meta['parts']):
        b=(HERE/f'{group}-{j:03}.xz.b64').read_bytes()
        assert len(b)==n and sha(b)==s
        pieces.append(b)
    compressed=base64.b64decode(b''.join(b''.join(pieces).split()),validate=True)
    assert sha(compressed)==meta['xz_sha256']
    data=lzma.decompress(compressed)
    assert len(data)==meta['bytes'] and sha(data)==meta['sha256']
    assert data.startswith(('JET-MINORS 1 '+group+' ').encode())
    return data

def validate(group,data):
    fields=data.decode('ascii').splitlines()
    header=fields.pop(0).split()
    prime=int(header[-1])
    dims={}
    minors={}
    pivots={}
    cycles=[]
    products=0
    factors=0
    current=[]
    it=iter(fields)
    for line in it:
        key,*v=line.split()
        if key=='sector':
            y,a,b,t,p,raw,stable,finite=map(int,v)
            dims[y]=(raw,stable,finite)
        elif key in ('upper','words','lower_pivots','stable','finite'):
            assert int(v[0])==len(v)-1==len(set(v[1:]))
            if key=='words':assert int(v[0])==raw
            if key in ('upper','lower_pivots'):assert int(v[0])==raw-stable
            if key=='stable':assert int(v[0])==stable
            if key=='finite':assert int(v[0])==finite
        elif key=='Q':
            u,w,n=map(int,v)
            assert n==dims[u][2] and w==u+1
            for j in range(n):
                tag,col,*row=next(it).split()
                assert tag=='split' and int(col)==j and len(row)%2==0
                assert all(0<=int(r)<dims[w][0] for r in row[::2])
                assert set(row[1::2])<={'1','-1'}
        elif key=='minor':
            title,det=v
            assert 0<int(det)<prime and title not in minors
            h,n,*rows=next(it).split()
            g,m,*cols=next(it).split()
            assert h=='rows' and g=='columns' and int(n)==int(m)==len(rows)==len(cols)
            assert len(set(rows))==len(set(cols))==int(n)
            minors[title]=int(n)
            pivots[title]=list(map(int,rows))
        elif key=='factor':
            factors+=1
        elif key=='product':
            assert int(v[0])*2==len(v)-1
            products+=1
        elif key=='cycles':
            assert int(v[0])==len(v)-1
            cycles=list(map(int,v[1:]))
    if group=='SU3':
        assert factors==240 and products==33
        incoming=minor6=minors['joint6']
        outgoing=sum(j<dims[8][2] for j in pivots['joint7'])
        assert minors['joint5']+minor6==dims[6][2]
        assert outgoing+minors['joint8']==dims[8][2]
        assert minors['joint7']+incoming==dims[7][2]
        assert len(cycles)+products==dims[7][2]-incoming-outgoing
        assert (incoming,outgoing,len(cycles))==(825,1037,1)
    elif group=='Sp3':
        assert minors['stable8']+minors['stable9']==dims[9][1]
        incoming,outgoing=minors['finite8'],minors['finite9']
        assert incoming+minors['restrict8']==minors['stable8']
        assert outgoing+minors['joint10']==dims[10][2]
        assert dims[9][2]==minors['detector9']==incoming+outgoing+len(cycles)
        assert (incoming,outgoing,len(cycles))==(1607,1081,1)
    else:raise ValueError(group)
    return dict(dimensions=dims,minor_orders=minors,cycles=cycles)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required.')
    parser=argparse.ArgumentParser()
    parser.add_argument('new',type=Path)
    dest=parser.parse_args().new
    dest.mkdir(parents=True,exist_ok=False)
    for group in ('Sp3','SU3'):
        raw=unpack(group)
        print(group,sha(raw),json.dumps(validate(group,raw)))
        (dest/group).mkdir()
        (dest/group/'certificate.txt').write_bytes(raw)
