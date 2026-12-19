"""Independent direct review of a full batch RHS archive; no Ward pivots used."""
import argparse, base64, gzip, hashlib, itertools as it, json, math, sys, zipfile
from collections import defaultdict
from pathlib import Path
sys.set_int_max_str_digits(0)
def sha(x): return hashlib.sha256(x).hexdigest()
def parse(x):
    a,_,b=x.partition('/'); a=int(a); b=int(b or 1)
    assert b>0 and math.gcd(a,b)==1
    return a,b
def native(path):
    if path.suffix=='.json': return json.loads(path.read_text())
    raw=base64.b64decode(path.read_bytes())
    assert sha(raw)=='2246b69a5339fbeccecbdbe9551dbe863b161ac347077cf0c24eafd91c6af26b'
    d=json.loads(gzip.decompress(raw)); br=[[[] for _ in range(52)] for _ in range(52)]
    for i,j,row in d['brackets']:
        br[i][j]=row; br[j][i]=[[k,-v] for k,v in row]
    w=[[dict(br[h][i]).get(i,0) for h in range(4)] for i in range(52)]
    def coord(v,e,f):
        num=2*sum(x*v[k] for k,x in br[e][f]); den=sum(x*w[e][k] for k,x in br[e][f]); assert num%den==0
        return num//den
    return dict(weights=[[coord(v,e,f) for e,f in zip(d['raising'],d['lowering'])] for v in w],raising=d['raising'],actions=[br[e] for e in d['raising']])
def check(archive,summary):
    with zipfile.ZipFile(archive) as z:
        p='factor-checkpoints/'; recraw=z.read('type-matter-receipt.json'); a=json.loads(recraw); w=a['ward_rhs']; s=json.loads(z.read(p+'complete-sum.json'))
        assert a['status']=='actual_rhs_assembled' and a['score_credit']==0
        assert sha(z.read(p+'input.txt'))==s['input_sha256']==z.read(p+'input.sha256').decode().strip()
        expected=[v for k,v in w['factor_values']]+w['generator_values']; actual=[x.split() for x in z.read(p+'stdout.txt').decode().splitlines()]
        assert actual==expected and len(actual)==s['query_count']
        blocks=[]; names={x[len(p):] for x in z.namelist() if x.startswith(p+'block-') and x.endswith('.txt')}; assert names==set(s['block_sha256'])
        for name,h in sorted(s['block_sha256'].items()):
            data=z.read(p+name); assert sha(data)==h
            head,*rows=data.decode().splitlines(); assert head==name[6:-4]+' '+str(len(actual)) and len(rows)==len(actual)
            blocks.append([x.split() for x in rows])
        assert len(blocks)==s['blocks']
        # Independent common-denominator integer identity for every block sum.
        for i,row in enumerate(actual):
            assert len(row)==5
            for k,x in enumerate(row):
                n,d=parse(x); terms=[parse(b[i][k]) for b in blocks]; D=math.lcm(d,*(v for _,v in terms)); assert sum(u*(D//v) for u,v in terms)==n*(D//d)
        log=z.read(p+'stderr.txt').decode(); assert log==w['transport_receipt']
        assert set(line.split()[1] for line in log.splitlines() if line.startswith('BLOCK_COMPLETE '))=={n[6:-4] for n in names}
        stats=[list(map(int,line.split()[1:])) for line in log.splitlines() if line.startswith('BATCH_GHOST ')]
        block_sums=5*len(actual); assert block_sums==s['exact_sum_checks']
    W=list(map(tuple,summary['weights'])); assert len(W)==52 and summary['raising']==[27,51,10,24]
    assert all(len(row)==52 for row in summary['actions'])
    def minus(x,y):return tuple(i-j for i,j in zip(x,y))
    def plus(x,y):return tuple(i+j for i,j in zip(x,y))
    def weight(q):return tuple(sum(W[i][k] for i in q) for k in range(4))
    groups=defaultdict(list); marks=defaultdict(list)
    for q in it.combinations(range(52),3):groups[weight(q)].append(q)
    for i,j in it.product(range(52),repeat=2):marks[plus(W[i],W[j])].append((i,j))
    assert sum(map(len,groups.values()))==22100 and sum(map(len,marks.values()))==2704
    def le(x,y):return all(i<=j for i,j in zip(x,y))
    def rows(t,standard=False):
        for u,A in groups.items():
            for v,B in groups.items():
                M=marks.get(minus(minus(t,u),v),())
                for i,j in M:
                    for x,y in it.product(A,B):
                        if not standard or le(x,y):yield i,j,x,y
    t=tuple(-x for x in a['terminal']); ordered=sorted(rows(t)); assert len(ordered)==len(set(ordered))==len(a['actual_rhs'])==a['literal_matter_rows']
    # All five literal rational columns are converted to exact integers,
    # independently, without choosing any subspace or changing equations.
    rat=[list(map(parse,v)) for v in a['actual_rhs']]; assert all(len(v)==5 for v in rat)
    Ds=[math.lcm(*(v[k][1] for v in rat)) for k in range(5)]
    Z={q:tuple(n*(D//d) for (n,d),D in zip(v,Ds)) for q,v in zip(ordered,rat)}; del rat
    zero=(0,)*5
    def signed(q):
        if len(set(q))!=len(q):return (),0
        return tuple(sorted(q)),(-1)**sum(i>j for k,i in enumerate(q) for j in q[k+1:])
    def val(i,j,x,y):
        x,s=signed(x); y,u=signed(y)
        return tuple(s*u*v for v in Z[i,j,x,y]) if s*u else zero
    for g,v in zip(w['generator_words'],w['generator_values'],strict=True):
        i,j,x,y=g; vals=[parse(c) for c in v]; assert all(D%d==0 for (_,d),D in zip(vals,Ds))
        assert Z[i,j,tuple(x),tuple(y)]==tuple(n*(D//d) for (n,d),D in zip(vals,Ds))
    swap=plucker=0
    for i,j,x,y in ordered:
        assert Z[i,j,x,y]==Z[i,j,y,x]; swap+=5
        if x>y or le(x,y):continue
        r=next(k for k in range(3) if x[k]>y[k]); seq=x[r:]+y[:r+1]; n=3-r; assert len(set(seq))==4
        out=[0]*5
        # Full alternating four-slot relation, including the original term.
        for ix in it.combinations(range(4),n):
            rest=tuple(k for k in range(4) if k not in ix); sign=(-1)**sum(k>l for k in ix for l in rest)
            v=val(i,j,x[:r]+tuple(seq[k] for k in ix),tuple(seq[k] for k in rest)+y[r+1:])
            for k in range(5):out[k]+=sign*v[k]
        assert out==list(zero);plucker+=5
    ward=0; counts=[]
    for e,action in zip(summary['raising'],summary['actions']):
        count=0
        for i,j,x,y in rows(minus(t,W[e]),True):
            count+=1; out=[0]*5
            def push(v,c):
                for k in range(5):out[k]+=c*v[k]
            for u,c in action[i]:push(val(u,j,x,y),c)
            for u,c in action[j]:push(val(i,u,x,y),c)
            for l,b in enumerate(x):
                for u,c in action[b]:push(val(i,j,x[:l]+(u,)+x[l+1:],y),c)
            for l,b in enumerate(y):
                for u,c in action[b]:push(val(i,j,x,y[:l]+(u,)+y[l+1:]),c)
            assert out==list(zero),(e,i,j,x,y);ward+=5
        counts.append(count)
    assert counts==w['ward_predecessor_counts'] and ward==w['exact_ward_coefficient_checks']
    assert sum(1 for _,_,x,y in ordered if le(x,y))==w['standard_source_words']
    return dict(scope='Independent direct integer review of complete literal RHS, not affine membership',archive_sha256=hashlib.file_digest(open(archive,'rb'),'sha256').hexdigest(),receipt_sha256=sha(recraw),terminal=a['terminal'],ghost_column=a['ghost']['column'],old_columns=5,ordered_rows=len(ordered),rhs_coefficients=5*len(ordered),block_count=len(blocks),block_sum_checks=block_sums,swap_checks=swap,plucker_checks=plucker,ward_checks=ward,ward_predecessor_counts=counts,generator_checks=5*len(w['generator_words']),denominator_bits=[D.bit_length() for D in Ds],nonzero_rhs_rows=sum(any(v) for v in Z.values()),nonzero_rhs_coefficients=sum(sum(x!=0 for x in v) for v in Z.values()),batch_transport_calls=len(stats),batch_node_visits=sum(v[1] for v in stats),batch_edges=sum(v[2] for v in stats),max_layer=max(v[4] for v in stats),score_credit=0)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('native',type=Path);p.add_argument('output',type=Path);a=p.parse_args();out=check(a.archive,native(a.native));a.output.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
