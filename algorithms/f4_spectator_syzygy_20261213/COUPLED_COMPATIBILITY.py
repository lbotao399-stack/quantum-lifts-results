"""Decide the entire four-spectator matter subsystem without evaluating old covectors.

The lower rank bound is a modular minor on all literal rows. The upper
bound and the complete RHS compatibility conditions are rational identities.
No finite-colour coordinates or homogeneous directions are removed.
"""
from ACTUAL_COUPLED_ROWS import split_rows, rawexp, canonical, straighten, axpy
from ACTUAL_MATTER_ROW import data, br, inv, signed, word, mask
from ACTUAL_LOCAL_BLOCK import eliminate
from itertools import combinations, product
import json
from pathlib import Path
import argparse

N = 52
MASKS = [(4398046517248,4398046517248),
         (4398046517248,4398046904320),
         (4398046644224,4398046777344),
         (4398046775296,4398046646272)]
PAIRS = [tuple(map(word,p)) for p in MASKS]
SIGNS = (1,-1,1)

def predecessor():
    # Independent input-bracket contraction rather than split_rows' output
    # ordering. Keep both orientations in the full 2704 pair coordinates.
    D=[[] for _ in range(N)]
    B=[[] for _ in range(N)]
    for i,j,d in inv: D[i].append((j,d))
    for i,j,d in data['metric']: B[i].append((j,int(d))
        )
    delta=[{} for _ in range(N)]
    for i,j in combinations(range(N),2):
        for t,z in br[i][j].items():
            for m,g in B[t]:
                for p,d in D[i]:
                    for q,e in D[j]:
                        w,s=signed((p,q))
                        if s:
                            axpy(delta[m],{w:z*g*d*e*s},1)
    pred=[]
    for z in delta:
        row={}
        for (p,q),v in z.items():
            axpy(row,{N*p+q:v,N*q+p:-v},1)
        pred.append(row)
    assert len(eliminate(pred))==52
    return pred

def scalar_polynomial_checks():
    # Independent product-rule derivation of the complete seven-position
    # RHS relation. For each b,c, the six spectator terms are exactly
    # E_{bc}; the same-column term adds 3 delta_{bc}.
    polys=[rawexp(pair) for pair in PAIRS[1:]]
    rel={}
    for s,p in zip(SIGNS,polys): axpy(rel,p,s)
    assert not rel
    checked=nonzero=terms=relations=0
    for b,c in product(range(N),repeat=2):
        total={}
        for i,(pair,poly) in enumerate(zip(PAIRS[1:],polys)):
            direct={}
            for m,v in poly.items():
                for j,(f,a) in enumerate(m):
                    if a==c:
                        z=tuple(sorted(m[:j]+((f,b),)+m[j+1:]))
                        axpy(direct,{z:v},1)
            expanded={}
            for j,w in enumerate(pair):
                for k,a in enumerate(w):
                    if a!=c: continue
                    new=list(pair)
                    new[j]=w[:k]+(b,)+w[k+1:]
                    cols,s=canonical(tuple(new))
                    if s: axpy(expanded,rawexp(cols),s)
            assert direct==expanded
            checked+=1
            nonzero+=bool(expanded)
            terms+=len(expanded)
            if b==c: axpy(expanded,poly,3)
            axpy(total,expanded,SIGNS[i])
        assert not total
        relations+=1
    assert (checked,nonzero,terms,relations)==(8112,756,30528,2704)
    return dict(individual_derivative_checks=checked,nonzero_derivatives=nonzero,
                derivative_terms=terms,all_colour_replacement_relations=relations)

def rank_mod(rows,p):
    piv={}
    ranks=[]
    minor_rows=[]
    minor_cols=[]
    det=1
    for i,row in enumerate(rows):
        z={k:v%p for k,v in row.items() if v%p}
        while z:
            k=min(z); t=z[k]
            if k not in piv:
                det=det*t%p
                minor_rows.append(i);minor_cols.append(k)
                d=pow(t,-1,p)
                piv[k]={j:v*d%p for j,v in z.items()}
                break
            for j,v in piv[k].items():
                a=(z.get(j,0)-t*v)%p
                if a: z[j]=a
                else: z.pop(j,None)
        if (i+1)%(N*N)==0: ranks.append(len(piv))
    # Column order is the recorded pivot order, not sorted order.
    assert det and ranks==[2652,5304,7956,7956]
    return dict(prime=p,ranks=ranks,minor_determinant_mod_p=det,
                minor_rows=minor_rows,minor_columns=minor_cols)

def main():
    assert __debug__
    ap=argparse.ArgumentParser()
    ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args()
    S=split_rows()
    assert len(S)==N*N
    pred=predecessor()
    cubes=sorted(set().union(*(set(z) for z in S)))
    assert len(cubes)==17468
    allrows=[]
    coords={}
    for pair in PAIRS:
        table={}
        for cube in cubes:
            cols,s=canonical(pair+(cube,))
            assert s==1
            table[cube]=straighten(cols)
        block=[]
        for row in S:
            z={}
            for cube,v in row.items(): axpy(z,table[cube],v)
            block.append(z)
        for q in pred:
            z={}
            for j,v in q.items(): axpy(z,block[j],v)
            assert not z
        for row in block:
            for k in row: coords.setdefault(k,len(coords))
        allrows.extend(block)
    for i in range(N*N):
        z={}
        for j,s in enumerate(SIGNS,1): axpy(z,allrows[j*N*N+i],s)
        assert not z
    rows=[{coords[k]:v for k,v in row.items()} for row in allrows]
    assert len(rows)==10816 and len(coords)==163149
    assert sum(map(len,rows))==500051
    # Upper bound: four local blocks each have 52 independent predecessor
    # relations; the fourth block is a literal signed sum of two others.
    upper=3*(N*N-52)
    assert upper==7956
    checks=scalar_polynomial_checks()
    # Save the complete coordinate dictionary and selected minor rows and
    # columns; the second prime is an independent arithmetic replay.
    receipt=dict(status='complete_four_spectator_compatibility',
                 score_change=0,spectators=MASKS,rows=len(rows),
                 incident_standard_columns=len(coords),nonzero_entries=500051,
                 local_predecessor_rank=52,local_predecessor_row_checks=4*52,
                 pluecker_row_checks=N*N,rational_rank_upper=upper,
                 rational_rank=upper,rational_left_nullity=len(rows)-upper,
                 scalar_rhs_checks=checks,
                 coordinate_order=[k for k,i in sorted(coords.items(),key=lambda z:z[1])],
                 modular_minors=[])
    for p in (1009,1048571):
        receipt['modular_minors'].append(rank_mod(rows,p))
        args.output.write_text(json.dumps(receipt,separators=(',',':'))+'\n')
        print('COMPLETE_COUPLED_RANK',p,receipt['modular_minors'][-1]['ranks'],
              receipt['modular_minors'][-1]['minor_determinant_mod_p'],flush=True)
    print('COMPLETE_COMPATIBILITY',json.dumps({k:v for k,v in receipt.items()
          if k not in ('coordinate_order','modular_minors')}),flush=True)

if __name__=='__main__': main()
