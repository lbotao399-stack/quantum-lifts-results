"""Actual F4 fixed-ghost coupled spectator rows in the full determinant ring.

All literal marked-pair equations in the selected spectator family are
retained, including their overlap under four-slot alternation. This is a
subset of the full augmented equation, not a replacement of the domain.
"""
from ACTUAL_MATTER_ROW import *
from standard_monomials import canonical, straighten, det, mul, check, add
from itertools import combinations, product
from shutil import copytree

def axpy(out,row,s):
    for k,v in row.items(): add(out,k,s*v)

def rawexp(cols):
    z={():1}
    for w in cols: z=mul(z,det(w))
    return z

def split_rows():
    # Independently contract the inverse metric on the output pair, not the
    # input pair as in ACTUAL_LOCAL_BLOCK. Each sorted exterior pair appears once.
    D=[[] for _ in range(52)]; B={}
    for i,j,d in inv: D[i].append((j,d))
    for i,j,d in data['metric']: B[i,j]=int(d)
    assert all(B.get((j,i),0)==v for (i,j),v in B.items())
    assert all(dict(D[j]).get(i,0)==d for i in range(52) for j,d in D[i])
    delta=[{} for _ in range(52)]
    for p,q in combinations(range(52),2):
        z={}
        for i,d in D[p]:
            for j,e in D[q]:
                for t,b in br[i][j].items(): add(z,t,d*e*b)
        for t,v in z.items():
            for a in range(52): add(delta[a],(p,q),v*B.get((t,a),0))
    out=[]
    for a,b in product(range(52),repeat=2):
        z={}
        for (p,q),d in delta[a].items():
            w,s=signed((p,q,b))
            if s: add(z,w,s*d)
        out.append(z)
    return out

def choose_family(x,u,v):
    # A nontrivial spectator Pluecker identity, with two original colours
    # retained and two distinct replacements. Select the smallest exact
    # weight displacement compatible with at least one full native mark.
    weight=lambda w:tuple(sum(c.weights[i][k] for i in w) for k in range(4))
    marks={}
    for a,b in product(range(52),repeat=2):
        marks.setdefault(weight((a,b)),[]).append((a,b))
    old=weight(x+x); gw=weight(u+v)
    candidates=[]
    for z in x:
        A,B=(i for i in x if i!=z)
        for C,D in combinations([i for i in range(52) if i not in x],2):
            w=weight((z,z,A,B,C,D))
            target=tuple(-a-b for a,b in zip(w,gw))
            if target not in marks: continue
            dist=sum(abs(a-b) for a,b in zip(w,old))
            # Prefer the same weight as the already evaluated local block.
            candidates.append((dist,z,A,B,C,D,w,target))
    assert candidates
    dist,z,A,B,C,D,w,target=min(candidates)
    raw=[((z,A,B),(z,C,D),1),((z,A,C),(z,B,D),-1),((z,A,D),(z,B,C),1)]
    family=[]
    for X,Y,s in raw:
        cols,t=canonical((X,Y)); assert t
        family.append((cols,s*t))
    assert len({q for q,s in family})==3
    rel={}
    for q,s in family: axpy(rel,straighten(q),s)
    assert not rel
    return family,marks[target],dist

def solve(rows):
    """Exact row elimination, all scalar columns first, all five old RHS last."""
    from ACTUAL_LOCAL_BLOCK import kernel5
    piv={}; constraints=[]
    for raw,rhs in rows:
        row={k:Fraction(v) for k,v in raw.items()}
        val=list(rhs)
        while row:
            k=min(row); t=row[k]
            if k not in piv:
                piv[k]=({j:v/t for j,v in row.items()},[v/t for v in val]);break
            old,b=piv[k]
            axpy(row,old,-t)
            val=[a-t*b for a,b in zip(val,b)]
        else:
            if any(val): constraints.append({k:v for k,v in enumerate(val) if v})
    cp,coeffs=kernel5(constraints)
    witnesses=[]
    for coef in coeffs:
        vals={}
        for k,(z,r) in sorted(piv.items(),reverse=True):
            v=sum(a*b for a,b in zip(r,coef))-sum(t*vals.get(j,0) for j,t in z.items() if j!=k)
            if v: vals[k]=v
        for row,r in rows:
            assert sum(t*vals.get(j,0) for j,t in row.items())==sum(a*b for a,b in zip(r,coef))
        witnesses.append({'old_coefficients':list(map(str,coef)),
                          'nonzero_standard_values':[[k,str(v)] for k,v in sorted(vals.items())]})
    return len(piv),[{str(k):str(v) for k,v in z.items()} for z in cp.values()],witnesses

def main():
    assert __debug__
    sys.set_int_max_str_digits(0)
    ap=argparse.ArgumentParser()
    ap.add_argument('--packet',type=Path,required=True)
    ap.add_argument('--local',type=Path,required=True)
    ap.add_argument('--work',type=Path,required=True)
    a=ap.parse_args()
    packet=a.packet.resolve(); old=json.loads(a.local.read_text())
    work=a.work.resolve(); work.mkdir(parents=True,exist_ok=False)
    prior=json.loads((packet/'old-evaluation-receipt.json').read_text())
    olddata=kernel()
    assert sha256(olddata).hexdigest()==prior['kernel_sha256']==old['old_kernel_sha256']
    from rebuild import TYPES
    assert set(prior['inputs'])==set(TYPES)
    for t,pins in prior['inputs'].items():
        assert digest(packet/'exact'/t)==pins['ghost_sha256']==TYPES[t]['sha256']
        assert digest(packet/'qx'/t)==pins['scalar_sha256']
    assert old['status']=='complete_local_block'
    receipt={'score_change':0,'scope':'actual fixed-ghost complete coupled spectator family only',
             'kernel_sha256':prior['kernel_sha256'],'standard_polynomial_control':check()}
    def save():
        (work/'coupled-receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    save()
    S=split_rows()
    assert len(S)==2704
    X,Y,U,V=old['fixed_spectators']; x,y,u,v=map(word,(X,Y,U,V))
    assert x==y and len(x)==3 and len(u)==len(v)==4
    rhs0=[tuple(map(Fraction,z)) for z in old['rhs']]
    assert len(rhs0)==len(S)
    for w in old['witnesses']:
        val={tuple(z[:3]):Fraction(z[3]) for z in w['nonzero_cube_values']}
        coef=list(map(Fraction,w['old_coefficients']))
        for s,r in zip(S,rhs0):
            assert sum(t*val.get(k,0) for k,t in s.items())==4*sum(a*b for a,b in zip(r,coef))
    # All split products use the complete 52-colour exterior domain.
    cube_words=sorted(set().union(*(set(z) for z in S)))
    family,compatible,dist=choose_family(x,u,v)
    spectators=[(x,y)]+[q for q,s in family]
    assert len(set(spectators))==4
    # Independently expand every distinct literal split product for each
    # spectator pair into polynomial monomials. This is an exact coefficient
    # comparison, not evaluation at random matrices.
    allrows=[]; literal_checks=0; nonstandard=0
    for pair in spectators:
        st={}
        for cube in cube_words:
            key,s=canonical(pair+(cube,))
            assert s==1
            z=straighten(key)
            lhs=rawexp(key); rhs={}
            for k,t in z.items(): axpy(rhs,rawexp(k),t)
            assert lhs==rhs,(pair,cube)
            literal_checks+=1
            nonstandard+=z!={key:1}
            st[cube]=z
        rows=[]
        for s in S:
            z={}
            for cube,t in s.items(): axpy(z,st[cube],t)
            rows.append(z)
        allrows.append(rows)
    # Four-slot alternation gives a genuine cross-spectator relation
    # for each of the 2704 marked pair rows, after full scalar straightening.
    for i in range(2704):
        z={}
        for j,(_,s) in enumerate(family,1): axpy(z,allrows[j][i],s)
        assert not z
    receipt.update({'spectators':[list(map(mask,q)) for q in spectators],
                    'relation_signs':[s for q,s in family],
                    'relation_weight_displacement':dist,'compatible_pair_count':len(compatible),
                    'complete_literal_pair_rows':2704*4,
                    'distinct_split_cube_words':len(cube_words),
                    'exact_polynomial_product_checks':literal_checks,
                    'nonstandard_split_products':nonstandard,
                    'complete_cross_spectator_row_identities':2704,
                    'independent_old_local_residual_checks':2704*len(old['witnesses'])})
    save()
    print('COMPLETE_CANONICAL_ROWS',json.dumps(receipt),flush=True)
    # Restore the authenticated old evaluator once, for the three *new*
    # spectator products. No old-input reconstruction or duplicate local solve.
    os.chdir(work)
    Path('kernel.txt').write_bytes(olddata)
    Path('full.txt').write_bytes((OLD/'full.txt').read_bytes())
    for d in ('exact','qx'): copytree(packet/d,work/d)
    run(sys.executable,OLD/'prepare.py')
    run('g++','-O3','-std=c++17','-I',OLD,HERE/'matter_old_evaluator.cpp',
        '-lgmpxx','-lgmp','-o','eval-old')
    pairkeys=list(product(range(52),repeat=2))
    compat=set(compatible)
    req=[(i,j,A,B,U,V) for A,B in (tuple(map(mask,q)) for q,s in family) for i,j in compatible]
    raw=run('./eval-old','--matter',input=''.join(' '.join(map(str,k))+'\n' for k in req),
            text=True,capture_output=True,timeout=2400).stdout
    vals=[tuple(map(Fraction,z.split())) for z in raw.splitlines()]
    assert len(vals)==len(req) and all(len(z)==5 for z in vals)
    # Independently regenerate all seven active-position fan words and
    # evaluate each distinct original old word once across the coupled family.
    rr=[row(i,j,word(A),word(B),u,v) for i,j,A,B,_,_ in req]
    keys=sorted(set().union(*(set(z) for z in rr)))
    raw=run('./eval-old','--old',input=''.join(' '.join(map(str,k))+'\n' for k in keys),
            text=True,capture_output=True,timeout=2400).stdout
    ov=[tuple(map(Fraction,z.split())) for z in raw.splitlines()]
    assert len(ov)==len(keys) and all(len(z)==5 for z in ov)
    ov=dict(zip(keys,ov))
    for z,v0 in zip(rr,vals): assert sum_row(z,ov)==v0
    table=dict(zip(req,vals));zero=(Fraction(0),)*5
    # Incompatible weights give literal zeros by the full old invariant
    # evaluator; the fan bracket preserves the total native weight.
    full=[rhs0]+[[table.get((i,j,mask(A),mask(B),U,V),zero) for i,j in pairkeys]
                  for (A,B),s in family]
    for i in range(2704):
        assert all(sum(s*full[j][i][k] for j,(_,s) in enumerate(family,1))==0 for k in range(5))
    receipt.update({'new_old_words':len(keys),'new_actual_rhs_rows':len(vals),
                    'new_nonzero_rhs_rows':sum(any(z) for z in vals),
                    'actual_cross_spectator_rhs_checks':2704*5,
                    'rhs':[[list(map(str,z)) for z in f] for f in full]})
    save()
    print('ACTUAL_COUPLED_RHS',len(keys),len(vals),sum(any(z) for z in vals),flush=True)
    rows=[(row,tuple(4*v for v in r)) for rs,fs in zip(allrows,full) for row,r in zip(rs,fs)]
    rank,constraints,witnesses=solve(rows)
    receipt.update({'status':'complete_fixed_ghost_coupled_system','scalar_pivots':rank,
                    'necessary_old_constraints':constraints,'witnesses':witnesses,
                    'complete_residual_checks':len(rows)*len(witnesses)})
    save()
    print('COUPLED_SOLVE',rank,len(constraints),len(witnesses),len(rows)*len(witnesses),flush=True)

if __name__=='__main__': main()
