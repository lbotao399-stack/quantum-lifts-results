"""Portable receipt derived from the actual rational tensors and rank logs."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from rebuild import PRIMES, TYPES

def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()

def factor_digest(directory):
    h=sha256()
    totals=[0,0]
    for path in sorted(Path(directory).iterdir()):
        if path.name.endswith('.done'):
            continue
        rows=path.read_bytes().splitlines(keepends=True)
        n=int(rows[0])
        assert n==len(rows)-1
        totals[0]+=1
        totals[1]+=n
        h.update(path.name.encode()+b'\n')
        h.update(rows[0])
        for row in sorted(rows[1:],key=lambda r:int(r.split(None,1)[0])):
            h.update(row)
    return dict(files=totals[0],rows=totals[1],sha256=h.hexdigest())

def quotient_copies(t,x):
    pivot={}
    with open('qx/'+t) as f:
        for _ in range(int(next(f))):
            k,*v=next(f).split()
            if int(k)>>60>=4:
                continue
            r=list(map(Fraction,v))
            assert len(r)==x
            for j in sorted(pivot):
                if r[j]:
                    r=[a-r[j]*b for a,b in zip(r,pivot[j])]
            if any(r):
                j=next(i for i,z in enumerate(r) if z)
                pivot[j]=[a/r[j] for a in r]
    return x-len(pivot)

def collect():
    # Cross-check every active quotient multiplicity from the earlier scalar theorem.
    doubled={'0020','0022','0200','1011','1012','1101','2002'}
    sizes={}
    dim=ker=copies=0
    rows=Path('full.txt').read_text().splitlines()
    for line in rows:
        t,y,x,n=line.split()
        y,x,n=map(int,(y,x,n))
        dim+=x*y
        copies+=x
        assert dim==n
        if y:
            assert int(Path('qy/'+t+'.done').read_text())==y
            assert digest('exact/'+t)==TYPES[t]['sha256']
            q=quotient_copies(t,x)
            assert q==1+(t in doubled)
            ker+=q*y
            sizes[t]=q
    assert set(sizes)==set(TYPES)
    assert (len(rows),copies,len(sizes),dim,ker)==(53,202,35,239,87)
    scalar={p.name for p in Path('qx').iterdir() if '_' in p.name}
    ghost={p.name for p in Path('qy').iterdir() if '_' in p.name}
    assert scalar==ghost
    checks=Path('exact_result.txt').read_text().splitlines()
    gram=Path('gram_result.txt').read_text().splitlines()
    assert checks[-2]=='dimension 239 scalar_rank 152'
    assert checks[-1].endswith('exact_rank 234 rank_k_on_kernel_at_least 3 restricted_rank_at_least 149')
    assert gram[-2:]==['1000003 234 149 152 3 5','1000033 234 149 152 3 5']
    assert gram[1]=='integer_gram_times_kernel 0 rational_rank_k 152'
    matrix=[list(map(int,row.split())) for row in Path('kernel.txt').read_text().splitlines()]
    assert len(matrix)==239 and all(len(row)==5 for row in matrix)
    return dict(
        input_commit='c778cd7c3ceb72ad8082d791b2aee5f0df082164',
        input_sha256='2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b',
        quotient_character_input='../f4_complete_source_20261124/seventh_ward_complete_inventory.json',
        scalar_types=len(rows),scalar_copies=copies,active_types=len(sizes),
        dimension=dim,scalar_bracket_nullity=ker,scalar_quotient_copies=sizes,
        seed_upper_bound_primes=PRIMES[:2],seed_reconstruction_primes=PRIMES,
        integer_seed_max_bits=max(x['bits'] for x in TYPES.values()),
        scalar_raw=factor_digest('qx'),ghost_raw=factor_digest('qy'),
        highest_weight_tests=Path('highest_result.txt').read_text().splitlines(),
        row_selection_prime=1009,solver=checks[-2:],independent_gram=gram,
        sha256={name:digest(name) for name in [
            'colour.dat','extra.dat','full.txt','exact_result.txt','gram_result.txt','kernel.txt']})

