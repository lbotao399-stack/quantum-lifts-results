"""Full ordered image of the original S^10 candidate by the root Hessian theorem."""
import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent/'higher_lifts_20261211'


def read(name):
    path = PREVIOUS/('so19-'+name)
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix=='.gz' else path.read_bytes())


def digest(x):
    return sha256(json.dumps(x,separators=(',',':')).encode()).hexdigest()


def multiplier(N,p,r):
    assert r%2 and p>=r+3
    return F(r*(r+1)*(r+2)*(2*N-3*p-3*r-1),2)


def reduced():
    frame = read('flavour-frame-efficient.json.gz')
    packet = read('complete-relation-image.json.gz')
    assert sha256((PREVIOUS/packet['frame_file']).read_bytes()).hexdigest()==packet['frame_sha256']
    coords = packet['coordinates']
    assert coords==frame['frame_coordinates'] and len(set(coords))==211
    basis = frame['full_basis']
    assert len(basis)==59169
    cols = {}
    for block in frame['blocks']:
        for j,kernel in zip(block['free_coordinates'],block['kernel'],strict=True):
            assert j not in cols
            v = {i:F(a) for i,a in kernel}
            assert len(v)==len(kernel) and v[j]==1
            assert set(v).intersection(coords)=={j}
            cols[j] = v
    assert set(cols)==set(coords)
    rows = packet['rows']
    assert [x['index'] for x in rows]==list(range(56))
    assert rows[54]['specification']==dict(pattern=['pm'],indices=[],plus=[0,1,2],minus=[0,1,2])
    assert rows[54]['Pfaffian_degree']==21
    mat = [[F(c) for c in row['coefficients']] for row in rows]
    independent = packet['independent_rows']
    assert independent==[1,9,18]
    minor = [[mat[i][j] for j in packet['minor_frame_columns']] for i in independent]
    (a,b,c),(d,e,f),(g,h,k) = minor
    assert a*(e*k-f*h)-b*(d*k-f*g)+c*(d*h-e*g)==-1692057600000
    for v,choice in zip(mat,packet['every_row_weights'],strict=True):
        assert len(v)==len(coords)
        assert all(c==sum(F(t)*mat[i][j] for t,i in zip(choice,independent,strict=True))
                   for j,c in enumerate(v))
    coeff = multiplier(19,10,5)
    full = [F(0)]*len(basis)
    values = [coeff*c for c in mat[54]]
    for j,t in zip(coords,values,strict=True):
        for i,x in cols[j].items():
            full[i] += t*x
    assert [full[j] for j in coords]==values
    for name in ['first-three-coordinates.json','next-six-coordinates.json']:
        obj = read(name)
        for j,w,c in zip(obj['coordinates'],obj['basis_words'],obj['values'],strict=True):
            assert basis[j]==w and full[j]==F(c)
    weights = [F(x)*coeff for x in packet['every_row_weights'][54]]
    assert weights==[1050,-420,-1260]
    return dict(multiplier=str(coeff),index=54,frame_coordinates=coords,
                frame_values=list(map(str,values)),dimension=len(basis),
                nonzero=sum(map(bool,full)),full_ordered_vector_sha256=digest(list(map(str,full))),
                native_direct_comparisons=9,relation_rows=independent,
                relation_weights=list(map(str,weights)),homogeneous=56-3,
                first_image_quotient=0)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    output = reduced()
    serialized = json.dumps(output,sort_keys=True,indent=2)+'\n'
    path = HERE/'first_image.json'
    if sys.argv[1:]==['--write']:
        path.write_text(serialized)
    else:
        assert path.read_text()==serialized
    print({k:v for k,v in output.items() if not k.startswith('frame')})
