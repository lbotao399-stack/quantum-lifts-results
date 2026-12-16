"""Decide how the new exact matter constraint meets the OLD affine Ward map.

No projection or new native scan. Read the authenticated old scalar
highest coordinates in their original order and contract every literal
scalar-bracket row with all five old kernel columns. Keep two old
homogeneous directions and distinguish rank of the image from actual
membership of the prescribed scalar values.
"""
import argparse,json,sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'f4_seventh_extension_20261212'
sys.path.insert(0,str(OLD))
from read_kernel import kernel

def add(b,row):
    v=list(map(F,row))
    for i,w in sorted(b.items()):
        t=v[i]
        if t:v=[x-t*y for x,y in zip(v,w)]
    p=next((i for i,x in enumerate(v) if x),None)
    if p is None:return False
    t=v[p];v=[x/t for x in v]
    for i,w in list(b.items()):
        t=w[p]
        if t:b[i]=[x-t*y for x,y in zip(w,v)]
    b[p]=v
    return True

def basis(rows):
    b={}
    for row in rows:add(b,row)
    return b

def null(b,n=5):
    f=[j for j in range(n) if j not in b]
    return [[F(int(j==k)) if j not in b else -b[j][k]
             for j in range(n)] for k in f]

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def strings(rows):return [[str(x) for x in row] for row in rows]

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--packet',type=Path,required=True)
    p.add_argument('--reviews',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    audit=json.loads((HERE/'twelve-type-matter-log-audit.json').read_text())
    # Use the independent review artifacts, not only producer summaries.
    for r in audit['records']:
        label=''.join(map(str,r['terminal']))
        files=list((args.reviews/label).rglob('independent-review.json'))
        assert len(files)==1,(label,files)
        a=json.loads(files[0].read_text())
        assert a['all_types_column_complete'] and a['score_credit']==0
        assert a['common_old_dimension']==r['old_rank']
        assert a['exact_residual_checks']==r['exact_residual_checks']
        x=a['records'][0]
        assert len(a['records'])==1
        assert x['terminal']==r['terminal'] and x['coordinates']==r['coordinates']
        assert x['rank']==r['augmented_rank'] and x['constraints']==r['constraints']
        assert x['rows']==r['ward_rows']+r['matter_rows']
    C=[list(map(F,row)) for r in audit['records'] for row in r['constraints']]
    cb=basis(C);assert len(cb)==1
    admissible=null(cb);assert len(admissible)==4
    assert all(dot(c,v)==0 for c in C for v in admissible)
    packet=json.loads((args.packet/'old-evaluation-receipt.json').read_text())
    raw=kernel()
    assert sha256(raw).hexdigest()==packet['kernel_sha256']
    K=[list(map(F,l.split())) for l in raw.decode().splitlines()]
    assert len(K)==239 and all(len(r)==5 for r in K)
    rows=[]; labels=[]; b={}; chosen=[]; nrows=0
    offset=0;seen=set()
    for line in (OLD/'full.txt').read_text().splitlines():
        label,g,s,end=line.split();g,s,end=map(int,(g,s,end))
        assert end==offset+g*s
        if g:
            seen.add(label)
            raw=(args.packet/'qx'/label).read_bytes()
            assert sha256(raw).hexdigest()==packet['inputs'][label]['scalar_sha256']
            lines=raw.decode().splitlines()
            assert int(lines[0])==len(lines)-1
            for line in lines[1:]:
                words=line.split()
                key=int(words[0]);v=list(map(F,words[1:]));assert len(v)==s
                if key>>60>=4:continue
                for j in range(g):
                    q=[sum(v[i]*K[offset+i*g+j][k] for i in range(s)) for k in range(5)]
                    rows.append(q);labels.append([label,key,j]);nrows+=1
                    if add(b,q):chosen.append((labels[-1],q))
        offset=end
    assert offset==239 and seen==set(packet['inputs']) and len(seen)==35
    assert len(b)==len(chosen)==3
    hom=null(b);assert len(hom)==2
    assert all(dot(r,h)==0 for r in rows for h in hom)
    # Direct image of the complete admissible old space on all original
    # scalar-bracket rows; this is a restriction of a linear map to an
    # exact solution kernel, never a cochain projection.
    R=[[dot(r,v) for v in admissible] for r in rows]
    restricted=basis(R)
    union=basis([r for _,r in chosen]+C)
    assert len(restricted)==len(union)-1
    assert len(restricted) in (2,3)
    # Independently verify the rank via kernel of the two row families,
    # including every original scalar-bracket row.
    common=null(union)
    assert all(dot(r,v)==0 for r in rows+C for v in common)
    assert len(common)==5-len(union)
    result=dict(scope='old scalar-value map and first complete actual matter condition only',
        original_scalar_bracket_rows=nrows,old_kernel_sha256=packet['kernel_sha256'],
        all_old_scalar_types_authenticated=len(seen),
        old_value_map_rank=len(b),old_homogeneous_basis=strings(hom),
        literal_value_basis=[dict(row=l,coefficients=list(map(str,r))) for l,r in chosen],
        old_matter_constraints=strings(C),admissible_old_basis=strings(admissible),
        matter_on_old_homogeneous=strings([[dot(c,h) for h in hom] for c in C]),
        combined_row_rank=len(union),common_homogeneous_basis=strings(common),
        restricted_old_value_map_rank=len(restricted),
        every_prescribed_old_value_extends_for_these_twelve_types=len(restricted)==3,
        score_credit=0)
    # If restricted rank is two, record the missing value compatibility
    # direction in the literal three-row value basis. The actual
    # prescribed RHS must then be evaluated; rank alone cannot decide it.
    S=[[dot(r,v) for v in admissible] for _,r in chosen]
    l=null(basis([[S[i][j] for i in range(3)] for j in range(4)]),3)
    assert len(l)==3-len(restricted)
    assert all(sum(v[i]*S[i][j] for i in range(3))==0 for v in l for j in range(4))
    result['missing_literal_value_relations']=strings(l)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
