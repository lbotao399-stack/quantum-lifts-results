"""Highest scalar images of the actual middle cycle under Y_ij -> eta X_r."""
from collections import Counter,defaultdict,deque
from itertools import combinations
import json
from math import gcd
from pathlib import Path

from flint import fmpq_mat, fmpz_mat

HERE=Path(__file__).resolve().parent
PAIRS=tuple(combinations(range(4),2))


def clean(poly):
    return {k:v for k,v in poly.items() if v}


def changes(labels,old,new):
    for j,k in enumerate(labels):
        if k==old:
            changed=list(labels)
            changed[j]=new
            yield tuple(sorted(changed))


def act_middle(poly,i,j):
    out=Counter()
    for (u,g,m,k),c in poly.items():
        for v in changes(u,i,j):
            out[v,g,m,k]-=c
        for v in changes(g,j,i):
            out[u,v,m,k]+=c
        if j in m and i not in m:
            v=tuple(i if n==j else n for n in m)
            out[u,g,tuple(sorted(v)),k]+=c if v[0]<v[1] else -c
        if k==j:
            out[u,g,m,i]+=c
    return clean(out)


def act_scalar(poly,i,j):
    out=Counter()
    for (u,grams),c in poly.items():
        for v in changes(u,i,j):
            out[v,grams]-=c
        for p,g in enumerate(grams):
            for v in changes(g,j,i):
                out[u,tuple(sorted((v,grams[1-p])))]+=c
    return clean(out)


def primitive(poly):
    leading=next(iter(sorted(poly)))
    factor=gcd(*(abs(n) for n in poly.values()))*(1 if poly[leading]>0 else -1)
    return {k:v//factor for k,v in poly.items()}


def descendants():
    initial=Counter()
    for t in json.loads((HERE.parent/"f4_complete_source_20261124/closed_product_rational.json").read_bytes())["terms"]:
        initial[tuple(t["omitted_flavours"]),tuple(t["scalar_bilinear"]),
                tuple(t["marked_pair"]),t["marked_bilinear_last"]]+=t["coefficient"]
    todo=deque([((4,4,4,2),(),dict(initial))]); chosen={}
    while todo:
        w,path,poly=todo.popleft()
        if w in chosen:
            if primitive(poly)!=primitive(chosen[w][1]):
                raise ArithmeticError("Unexpected weight multiplicity in the ten middle descendants")
            continue
        chosen[w]=(path,poly)
        for i in range(3):
            derived=act_middle(poly,i+1,i)
            if derived:
                weight=list(w); weight[i]-=1; weight[i+1]+=1
                todo.append((tuple(weight),path+(i,),derived))
    if len(chosen)!=10:
        raise ArithmeticError("Middle determinant-twisted symmetric square mismatch")
    return chosen


def weight(term):
    omitted,grams=term
    return tuple(3-omitted.count(i)+sum(g.count(i) for g in grams) for i in range(4))


def calculate():
    weights=defaultdict(list)
    for _,(word,poly) in descendants().items():
        for pair in PAIRS:
            for r in range(4):
                out=Counter()
                for (u,g,m,k),c in poly.items():
                    if m==pair:
                        out[u,tuple(sorted((g,tuple(sorted((k,r))))))]+=c
                out=clean(out)
                if out:
                    w=weight(next(iter(out)))
                    if any(weight(t)!=w for t in out):
                        raise ArithmeticError("Inhomogeneous scalar substitution")
                    weights[w].append(((word,pair,r),out))
    all_dim=0; sectors=[]
    for w,records in sorted(weights.items(),reverse=True):
        keys=sorted(set().union(*(r for _,r in records)))
        mat=fmpq_mat([[r.get(k,0) for k in keys] for _,r in records])
        independent=mat.transpose().rref()[0].tolist()
        pivots=[next(j for j,v in enumerate(row) if v) for row in independent if any(row)]
        all_dim+=len(pivots)
        if tuple(sorted(w,reverse=True))!=w:
            continue
        rows=[]
        for pos in pivots:
            residual={}
            for i in range(3):
                residual.update({(i,t):v for t,v in act_scalar(records[pos][1],i,i+1).items()})
            rows.append(residual)
        raised=sorted(set().union(*rows))
        system=fmpz_mat(len(raised),len(pivots),[r.get(k,0) for k in raised for r in rows])
        ker,dim=system.nullspace()
        for k in range(dim):
            coeff=[int(ker[j,k]) for j in range(len(pivots))]
            divisor=gcd(*coeff); coeff=[c//divisor for c in coeff]
            combo=[]; highest=Counter()
            for t,p in zip(coeff,pivots):
                if t:
                    label,poly=records[p]
                    combo.append((t,*label))
                    highest.update({u:t*v for u,v in poly.items()})
            highest=clean(highest)
            if not highest or any(act_scalar(highest,i,i+1) for i in range(3)):
                raise ArithmeticError("Highest constituent did not reconstruct")
            sectors.append({"shape":w,"combination":combo,"terms":[(v,*t) for t,v in sorted(highest.items())]})
    # Weyl's dimension formula cross-checks the entire finite span of actual images.
    from fractions import Fraction
    from math import prod
    dimension=sum(prod(Fraction(w[i]-w[j]+j-i,j-i) for i,j in PAIRS)
                  for s in sectors for w in [s["shape"]])
    if dimension!=all_dim:
        raise ArithmeticError(("Incomplete highest list",dimension,all_dim))
    from characters import ordinary_counts
    from weight_check import character_dimension
    for sector in sectors:
        shape=sector["shape"]
        marked,scalar=ordinary_counts(shape)
        if (marked,scalar)!=tuple(character_dimension(shape,mode) for mode in (True,False)):
            raise ArithmeticError("Degree-thirteen characters disagree")
        sector.update(one_marked_cochains=marked,scalar_cochains=scalar)
    return {"middle_descendants":10,"pair_jet_substitutions":24,"formal_image_dimension":all_dim,
            "highest_sectors":sectors}


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",type=Path)
    args=parser.parse_args()
    result=calculate()
    rendered=json.dumps(result,indent=2)+"\n"
    if args.write:
        args.write.write_text(rendered)
    elif json.loads((HERE/"substitution.json").read_bytes())!=json.loads(rendered):
        raise ValueError("Saved substitutions changed")
    print(result["formal_image_dimension"],[(s["shape"],len(s["terms"])) for s in result["highest_sectors"]])
