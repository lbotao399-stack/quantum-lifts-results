"""Actual complete local matter block, with all five old coefficients free.

No selection operator: row elimination on all 2704 literal source equations
against all 22100 cube coordinates. Fixed spectator words are a control of
the full coupled solve, not a restriction of the final domain.
"""
from ACTUAL_MATTER_ROW import *
from itertools import combinations, product
from math import prod
from shutil import copytree

def addrow(out,k,v):
    if v:
        out[k]=out.get(k,0)+v
        if not out[k]:
            del out[k]

def axpy(out,row,s):
    for k,v in row.items():
        addrow(out,k,s*v)

def eliminate(rows):
    piv={}
    for row in rows:
        row={k:Fraction(v) for k,v in row.items() if v}
        while row:
            k=min(row);v=row[k]
            if k not in piv:
                piv[k]={j:t/v for j,t in row.items()}
                break
            axpy(row,piv[k],-v)
    return piv

def kernel5(rows):
    piv=eliminate(rows)
    ans=[]
    for f in range(5):
        if f in piv:
            continue
        x=[Fraction(i==f) for i in range(5)]
        for k,row in sorted(piv.items(),reverse=True):
            x[k]=-sum(v*x[j] for j,v in row.items() if j!=k)
        ans.append(x)
    return piv,ans

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def main():
    assert __debug__
    sys.set_int_max_str_digits(0)
    ap=argparse.ArgumentParser()
    ap.add_argument('--work',type=Path,required=True)
    ap.add_argument('--packet',type=Path,required=True)
    ap.add_argument('--previous',type=Path,required=True)
    a=ap.parse_args()
    packet=a.packet.resolve()
    previous=json.loads(a.previous.read_text())
    work=a.work.resolve();work.mkdir(parents=True,exist_ok=False)
    prior=json.loads((packet/'old-evaluation-receipt.json').read_text())
    olddata=kernel()
    from rebuild import TYPES
    assert sha256(olddata).hexdigest()==prior['kernel_sha256']==previous['kernel_sha256']
    assert set(prior['inputs'])==set(TYPES)
    for t,pins in prior['inputs'].items():
        assert digest(packet/'exact'/t)==pins['ghost_sha256']==TYPES[t]['sha256']
        assert digest(packet/'qx'/t)==pins['scalar_sha256']
    os.chdir(work)
    Path('kernel.txt').write_bytes(olddata)
    Path('full.txt').write_bytes((OLD/'full.txt').read_bytes())
    for d in ('exact','qx'):
        copytree(packet/d,work/d)
    run(sys.executable,OLD/'prepare.py')
    run('g++','-O3','-std=c++17','-I',OLD,HERE/'matter_old_evaluator.cpp',
        '-lgmpxx','-lgmp','-o','eval-old')
    receipt={'score_change':0,'old_kernel_sha256':prior['kernel_sha256'],
             'scope':'one complete local ordered-pair matter block; no global augmented decision'}
    def save():
        Path('local-block-receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    oldrow=previous['last_complete_row']
    aa,bb,X,Y,U,V=oldrow['source']
    x,y,u,v=map(word,(X,Y,U,V))
    pairs=list(product(range(52),repeat=2))
    queries=''.join(f'{i} {j} {X} {Y} {U} {V}\n' for i,j in pairs)
    raw=run('./eval-old','--matter',input=queries,text=True,capture_output=True,timeout=900).stdout
    rhs=[tuple(map(Fraction,s.split())) for s in raw.splitlines()]
    assert len(rhs)==2704 and all(len(z)==5 for z in rhs)
    assert rhs[52*aa+bb]==tuple(map(Fraction,oldrow['coefficients']))
    weight=lambda w:tuple(sum(c.weights[i][k] for i in w) for k in range(4))
    fixed=weight(x+y+u+v)
    compatible=[(i,j) for i,j in pairs if not any(a+b+d for a,b,d in zip(c.weights[i],c.weights[j],fixed))]
    assert all(not any(rhs[52*i+j]) for i,j in pairs if (i,j) not in set(compatible))
    # Independent Python fan generator; compare every potentially nonzero row.
    rr={52*i+j:row(i,j,x,y,u,v) for i,j in compatible}
    keys=sorted(set().union(*(set(z) for z in rr.values())))
    query=''.join(' '.join(map(str,k))+'\n' for k in keys)
    raw=run('./eval-old','--old',input=query,text=True,capture_output=True,timeout=900).stdout
    values=[tuple(map(Fraction,s.split())) for s in raw.splitlines()]
    assert len(values)==len(keys)
    values=dict(zip(keys,values))
    for p,R in rr.items():
        assert sum_row(R,values)==rhs[p]
    receipt.update({'fixed_spectators':[X,Y,U,V],
                    'full_pair_rows':2704,'weight_compatible_rows':len(compatible),
                    'independent_fan_rows':len(rr),'distinct_old_words':len(keys),
                    'nonzero_rhs_rows':sum(any(z) for z in rhs),
                    'rhs':[[str(v) for v in z] for z in rhs]})
    save()
    # Build all literal source split rows 4K*: ordered pair -> exterior cube.
    # Use original metric, not the auxiliary positive form.
    D=[[] for _ in range(52)];B=[[] for _ in range(52)]
    for i,j,d in inv:
        D[i].append((j,d))
    for i,j,d in data['metric']:
        B[i].append((j,int(d)))
    delta=[{} for _ in range(52)]
    for i,j in combinations(range(52),2):
        for t,z in br[i][j].items():
            for m,g in B[t]:
                for p,d in D[i]:
                    for q,e in D[j]:
                        w,s=signed((p,q))
                        if s:
                            addrow(delta[m],w,z*g*d*e*s)
    cubes=list(combinations(range(52),3));ix={w:i for i,w in enumerate(cubes)}
    S=[]
    for i,j in pairs:
        z={}
        for (p,q),v in delta[i].items():
            w,s=signed((p,q,j))
            if s:
                addrow(z,ix[w],s*v)
        S.append(z)
    assert len(cubes)==22100
    # Eliminate only cube variables; five old coefficients are kept free.
    n=len(cubes)
    rows=[]
    for p,z in enumerate(S):
        rowp=dict(z)
        for k,v in enumerate(rhs[p]):
            if v:
                rowp[n+k]=-4*v
        rows.append(rowp)
    piv=eliminate(rows)
    constraints=[{k-n:v for k,v in z.items()} for i,z in piv.items() if i>=n]
    cp,coeffs=kernel5(constraints)
    # Independent complete compatibility test via J*: ordered-pair source
    # predecessors. Compare the entire nullspace on the five old columns.
    Jrows=[]
    for i in range(52):
        Jrows.append({k:v for k in range(5) if (v:=sum(
            d*(rhs[52*p+q][k]-rhs[52*q+p][k])
            for (p,q),d in delta[i].items()))})
    jp,jcoeffs=kernel5(Jrows)
    assert len(jp)==len(cp)
    assert all(not dot([z.get(k,0) for k in range(5)],c0)
               for z in Jrows for c0 in coeffs)
    assert all(not dot([z.get(k,0) for k in range(5)],c0)
               for z in constraints for c0 in jcoeffs)
    # Solve each admissible combination by back substitution, retaining
    # every free cube coordinate as an independent homogeneous variable.
    # Zero is used only for this particular witness, not for the global solve.
    witnesses=[]
    for coef in coeffs:
        vals={n+k:v for k,v in enumerate(coef) if v}
        for k,z in sorted(piv.items(),reverse=True):
            if k<n:
                v=-sum(t*vals.get(j,0) for j,t in z.items() if j!=k)
                if v:
                    vals[k]=v
        for p,z in enumerate(S):
            assert sum(v*vals.get(k,0) for k,v in z.items())==4*dot(rhs[p],coef)
        witnesses.append({'old_coefficients':list(map(str,coef)),
                          'nonzero_cube_values':[[*cubes[k],str(v)] for k,v in sorted(vals.items()) if k<n]})
    receipt.update({'cube_coordinates':n,'cube_pivots':sum(k<n for k in piv),
                    'all_free_cube_indices':[i for i in range(n) if i not in piv],
                    'old_compatibility_equations':[{str(k):str(v) for k,v in z.items()} for z in constraints],
                    'independent_predecessor_equations':[{str(k):str(v) for k,v in z.items()} for z in Jrows],
                    'witnesses':witnesses,'exact_residual_checks':2704*len(witnesses),
                    'status':'complete_local_block'})
    save()
    print('LOCAL_BLOCK',json.dumps({k:v for k,v in receipt.items() if k not in ('rhs','all_free_cube_indices','witnesses','independent_predecessor_equations','old_compatibility_equations')}),
          'witnesses',len(witnesses),'nonzero_cube_values',[len(z['nonzero_cube_values']) for z in witnesses],flush=True)

if __name__=='__main__':
    main()
