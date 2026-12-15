"""Complete literal matter equations at the unique highest four-ghost pair.

All 525 standard nine-scalar words, 1027 simple-root predecessor equations,
64 ordered matter rows and five old columns. This is an actual complete
extremal-type restriction, not the global augmented problem.
"""
from ACTUAL_MATTER_ROW import *
from ACTUAL_COUPLED_ROWS import split_rows
from ACTUAL_LOCAL_BLOCK import eliminate, kernel5
from standard_monomials import canonical, straighten, expansion, add
from prepare import weights, coords
from itertools import combinations, product
from shutil import copytree

def plus(a,b): return tuple(x+y for x,y in zip(a,b))
def minus(a,b): return tuple(x-y for x,y in zip(a,b))
def weight(w):
    return tuple(sum(weights[i][k] for i in w) for k in range(4))
def axpy(out,row,s):
    for k,v in row.items(): add(out,k,s*v)
def le(a,b): return all(x<=y for x,y in zip(a,b))
GROUPS={}
for t in combinations(range(52),3): GROUPS.setdefault(weight(t),[]).append(t)
def triples(target):
    for a,A in GROUPS.items():
        for b,B in GROUPS.items():
            C=GROUPS.get(minus(minus(target,a),b),())
            if not C: continue
            for x in A:
                for y in B:
                    if le(x,y):
                        for z in C:
                            if le(y,z): yield (x,y,z)
def raw_triple_count(target):
    return sum(len(A)*len(B)*len(GROUPS.get(minus(minus(target,a),b),()))
               for a,A in GROUPS.items() for b,B in GROUPS.items())
def canonical_add(z,cols,coef):
    q,s=canonical(cols)
    if s: add(z,q,s*coef)
def strow(raw):
    out={}
    for q,v in raw.items(): axpy(out,straighten(q),v)
    return out
def poly(row):
    out={}
    for q,v in row.items(): axpy(out,expansion(q),v)
    return out
def literal_ward(cols,e):
    # Independently differentiate each scalar colour in the full flavour
    # polynomial, not the determinant words used by the row producer.
    out={}
    for mon,v in expansion(cols).items():
        for p,(fl,a) in enumerate(mon):
            for b,t in br[e][a].items():
                m=tuple(sorted(mon[:p]+((fl,b),)+mon[p+1:]))
                add(out,m,v*t)
    return out
def ward(cols,e):
    raw={}
    for p,w0 in enumerate(cols):
        for w1,v in action(w0,e).items():
            canonical_add(raw,cols[:p]+(w1,)+cols[p+1:],v)
    z=strow(raw)
    assert poly(z)==literal_ward(cols,e)
    return z
def all_matter(target):
    pairs={}
    for a,b in product(range(52),repeat=2):
        pairs.setdefault(plus(weights[a],weights[b]),[]).append((a,b))
    for a,A in GROUPS.items():
        for b,B in GROUPS.items():
            marks=pairs.get(minus(minus(target,a),b),())
            for x,y,(i,j) in product(A,B,marks): yield i,j,x,y
def independent_split():
    # This independently raises the INPUT bracket indices, rather than
    # the output-pair contraction in split_rows().
    D=[[] for _ in range(52)]; B=[[] for _ in range(52)]
    for i,j,d in inv: D[i].append((j,d))
    for i,j,d in data['metric']: B[i].append((j,int(d)))
    delta=[{} for _ in range(52)]
    for i,j in combinations(range(52),2):
        for t,z in br[i][j].items():
            for m,g in B[t]:
                for p,d in D[i]:
                    for q,e in D[j]:
                        w,s=signed((p,q))
                        if s: add(delta[m],w,z*g*d*e*s)
    out=[]
    for a,b in product(range(52),repeat=2):
        z={}
        for (p,q),v in delta[a].items():
            w,s=signed((p,q,b))
            if s: add(z,w,s*v)
        out.append(z)
    return out

def main():
    assert __debug__
    sys.set_int_max_str_digits(0)
    ap=argparse.ArgumentParser()
    ap.add_argument('--packet',type=Path,required=True)
    ap.add_argument('--work',type=Path,required=True)
    a=ap.parse_args(); packet=a.packet.resolve(); work=a.work.resolve()
    work.mkdir(parents=True,exist_ok=False)
    olddata=kernel(); prior=json.loads((packet/'old-evaluation-receipt.json').read_text())
    from rebuild import TYPES
    assert sha256(olddata).hexdigest()==prior['kernel_sha256']
    assert set(prior['inputs'])==set(TYPES)
    for t,pins in prior['inputs'].items():
        assert digest(packet/'exact'/t)==pins['ghost_sha256']==TYPES[t]['sha256']
        assert digest(packet/'qx'/t)==pins['scalar_sha256']
    U=c.high[4][0]; u=word(U)
    assert len(u)==4 and weight(u)==(0,0,2,1)
    for e in data['raising']: assert not action(u,e)
    assert all(not br[i][j] for i,j in combinations(u,2))
    # Both dotted factors are the same literal highest exterior word.
    # The spin transfer vanishes because every insertion repeats a colour.
    target=tuple(-2*x for x in weight(u))
    assert target==(0,0,-4,-2)
    basis=sorted(triples(target)); ix={q:i for i,q in enumerate(basis)}
    assert len(basis)==len(ix)==525 and raw_triple_count(target)==7176
    N=len(basis)
    rows=[]; counts=[]; labels=[]
    def append(z,r,label):
        row={ix[q]:Fraction(v) for q,v in z.items()}
        row.update({N+i:-Fraction(v) for i,v in enumerate(r) if v})
        rows.append(row); labels.append(label)
    for e in data['raising']:
        source=minus(target,weights[e])
        pp=sorted(triples(source)); assert len(set(pp))==len(pp)
        counts.append([raw_triple_count(source),len(pp)])
        for q in pp: append(ward(q,e),[0]*5,['ward',e,q])
    assert counts==[[4122,329],[4122,329],[2022,174],[2808,195]],counts
    assert len(rows)==1027
    assert len(eliminate(rows))==521 # complete character multiplicity 4
    matter=sorted(all_matter(target))
    assert len(matter)==len(set(matter))==64
    S=split_rows(); assert S==independent_split()
    raw_rows=[]
    for i,j,x,y in matter:
        z={}
        for t,v in S[52*i+j].items(): canonical_add(z,(x,y,t),v)
        r=strow(z)
        assert poly(r)==poly(z)
        raw_rows.append(r)
    receipt={'scope':'complete literal extremal 0042 matter restriction; not global membership',
             'score_credit':0,'kernel_sha256':prior['kernel_sha256'],
             'ghost_word':list(u),'scalar_raw_ordered_words':7176,
             'scalar_standard_words':N,'ward_source_counts':counts,
             'ward_rank':521,'literal_matter_rows':len(matter),
             'independent_split_rows':2704,'polynomial_row_checks':1091,
             'status':'left_complete'}
    def save():
        (work/'extremal-receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    save(); print('LEFT_COMPLETE',json.dumps(receipt),flush=True)
    os.chdir(work)
    Path('kernel.txt').write_bytes(olddata)
    Path('full.txt').write_bytes((OLD/'full.txt').read_bytes())
    for d in ('exact','qx'): copytree(packet/d,work/d)
    run(sys.executable,OLD/'prepare.py')
    run('g++','-O3','-std=c++17','-I',OLD,HERE/'matter_old_evaluator.cpp',
        '-lgmpxx','-lgmp','-o','eval-old')
    # One persistent evaluator for all actual old words. Separate forward
    # matter evaluation is compared with literal Python fan reconstruction.
    rr=[row(i,j,x,y,u,u) for i,j,x,y in matter]
    keys=sorted(set().union(*(set(z) for z in rr)))
    queries=[(i,j,mask(x),mask(y),U,U) for i,j,x,y in matter]
    receipt['distinct_old_words']=len(keys)
    receipt['old_word_terms']=sum(map(len,rr))
    receipt['status']='actual_rhs_pending';save()
    vals=run('./eval-old','--old',input=''.join(' '.join(map(str,k))+'\n' for k in keys),
             text=True,capture_output=True,timeout=1800).stdout
    vals=[tuple(map(Fraction,s.split())) for s in vals.splitlines()]
    assert len(vals)==len(keys) and all(len(v)==5 for v in vals)
    oldvals=dict(zip(keys,vals))
    rhs=[sum_row(z,oldvals) for z in rr]
    receipt['actual_rhs']=[[str(v) for v in z] for z in rhs]
    receipt['old_word_values']=[[list(k),list(map(str,oldvals[k]))] for k in keys]
    receipt['status']='actual_rhs_assembled';save()
    vals=run('./eval-old','--matter',input=''.join(' '.join(map(str,k))+'\n' for k in queries),
             text=True,capture_output=True,timeout=1800).stdout
    vals=[tuple(map(Fraction,s.split())) for s in vals.splitlines()]
    assert vals==rhs
    for z,r,q in zip(raw_rows,rhs,queries):
        # Same fixed 4K* and 2F convention as ACTUAL_LOCAL_BLOCK;
        # retain the uniform nonzero physical prefactor separately.
        append(z,[4*v for v in r],['matter',list(q)])
    assert len(rows)==1091
    piv=eliminate(rows)
    free=[i for i in range(N+5) if i not in piv]
    witnesses=[]
    for f in free:
        v={f:Fraction(1)}
        for i,z in sorted(piv.items(),reverse=True):
            t=-sum(x*v.get(j,0) for j,x in z.items() if j!=i)
            if t: v[i]=t
        for z in rows: assert sum(x*v.get(j,0) for j,x in z.items())==0
        assert all(v.get(j,0)==(j==f) for j in free)
        witnesses.append([[j,str(x)] for j,x in sorted(v.items())])
    old_constraints=[{j-N:v for j,v in z.items()} for i,z in piv.items() if i>=N]
    cp,oldfree=kernel5(old_constraints)
    # Independent rank lower bound by full original modular matrix, no
    # rational reduction pivots reused. Reject bad denominators.
    from flint import nmod_mat
    ranks={}
    for p in (1000003,1000033,1048571):
        if any(v.denominator%p==0 for z in rows for v in z.values()): continue
        M=nmod_mat(len(rows),N+5,p)
        for i,z in enumerate(rows):
            for j,v in z.items(): M[i,j]=v.numerator*pow(v.denominator,-1,p)%p
        ranks[str(p)]=M.rank()
    assert ranks and max(ranks.values())==len(piv)
    receipt.update({'status':'complete_exact_extremal_system',
        'left_rank':sum(i<N for i in piv),'augmented_rank':len(piv),
        'independent_modular_ranks':ranks,'full_free_coordinates':free,
        'old_constraints':[{str(j):str(v) for j,v in z.items()} for z in cp.values()],
        'all_old_homogeneous_and_admissible_directions':[list(map(str,z)) for z in oldfree],
        'all_kernel_witnesses':witnesses,'nonzero_rhs_rows':sum(any(z) for z in rhs),
        'exact_full_residual_checks':len(rows)*len(witnesses),
        'basis':basis,'row_labels':labels,
        'original_rows':[[[j,str(v)] for j,v in sorted(z.items())] for z in rows]})
    save()
    print('EXTREMAL_COMPLETE',json.dumps({k:v for k,v in receipt.items() if k not in
          ('basis','row_labels','original_rows','all_kernel_witnesses','actual_rhs','old_word_values')}),flush=True)

if __name__=='__main__': main()
