"""Independent SO(11) active-pair Q1 check using actual antisymmetric matrices.

The repository's trace-reconnection routines are not imported. We explicitly
sum all 55 matrix generators and multiply a six-generator exterior algebra.
The matrix-basis completeness and adjoint Casimir identities are exhaustive;
the 159 complete words are additional exact integer evaluation controls.
"""
from pathlib import Path
from itertools import combinations,product
from functools import lru_cache
from fractions import Fraction
import json,time
import numpy as np

N=11
LIMIT=2**63-1
ODD=set('abc+-')
SIGNS={'a':-1,'b':1,'c':-1}
SCALAR={'a':'A','b':'B','c':'C'}

def sign_masks(a,b):
    if a&b:return 0
    return -1 if sum((b&((1<<i)-1)).bit_count() for i in range(6) if a>>i&1)%2 else 1

def exterior_word(tokens):
    if len(tokens)!=len(set(tokens)):return 0,()
    sign=(-1)**sum(a>b for i,a in enumerate(tokens) for b in tokens[i+1:])
    return sign,tuple(sorted(tokens))

def pair_sign(left,right):
    """Expand the three odd differences, separately from the source algorithm."""
    target=tuple(left)+tuple(3+i for i in right)
    terms={}
    for bits in product((0,1),repeat=3):
        sequence=tuple(i+3*bits[i] for i in range(3))
        sg,word=exterior_word(sequence)
        terms[word]=terms.get(word,0)+sg*(-1)**sum(bits)
    lhs=(-1)**(((len(left)+1)%2)*len(right)+len(left)+len(right))
    return terms.get(target,0)*lhs

def generators():
    out=[]
    for i,j in combinations(range(N),2):
        t=np.zeros((N,N),dtype=np.int64);t[i,j]=1;t[j,i]=-1
        out.append(t)
    return out

def maxabs(a):return int(np.abs(a).max())

def mproduct(p,q):
    out={}
    for a,A in p.items():
        for b,B in q.items():
            s=sign_masks(a,b)
            if not s:continue
            bound=N*maxabs(A)*maxabs(B)
            assert bound<=LIMIT,'matrix multiplication could overflow'
            C=s*(A@B);k=a|b
            if k in out:
                assert maxabs(out[k])+bound<=LIMIT,'matrix sum could overflow'
                out[k]+=C
            else:out[k]=C
    return {k:v for k,v in out.items() if v.any()}

def sproduct(p,q):
    out={}
    for a,A in p.items():
        for b,B in q.items():
            s=sign_masks(a,b)
            if s:out[a|b]=out.get(a|b,0)+s*A*B
    return {k:v for k,v in out.items() if v}

def trace(mats):
    p={0:np.eye(N,dtype=np.int64)}
    for m in mats:p=mproduct(p,m)
    out={}
    for mask,M in p.items():
        assert N*maxabs(M)<=LIMIT
        v=int(np.trace(M))
        if v:out[mask]=v
    return out

def multitrace(traces):
    p={0:1}
    for tr in traces:p=sproduct(p,trace(tr))
    return p

def add(p,q,c):
    for k,v in q.items():
        p[k]=p.get(k,0)+c*v
        if not p[k]:del p[k]

def assignment(seed):
    rng=np.random.default_rng(seed)
    def matrix():
        x=rng.integers(-1,2,size=(N,N),dtype=np.int64)
        u=np.triu(x,1);return u-u.T
    fields={x:{0:matrix()} for x in 'ABC'}
    fields['+']={1<<i:matrix() for i in range(3)}
    fields['-']={1<<i:matrix() for i in range(3,6)}
    return fields

def commutator(t,p):return {a:t@x-x@t for a,x in p.items()}

def matrix_audit(rows,seed,Ts):
    fields=assignment(seed)
    comm={c:[commutator(t,fields[c]) for t in Ts] for c in '+-'}
    @lru_cache(None)
    def eval_word(word):return multitrace([[fields[c] for c in tr] for tr in word])
    checked=0;nonzero=0;maxcoefficient=0
    for row in rows:
        word=row['input'];flat=[c for tr in word for c in tr]
        loc=[(i,j) for i,tr in enumerate(word) for j in range(len(tr))]
        parity=[int(c in ODD) for c in flat]
        result={}
        for i,j in combinations(range(len(flat)),2):
            if flat[i] in SCALAR and SCALAR[flat[i]]==flat[j]:psi=flat[i]
            elif flat[j] in SCALAR and SCALAR[flat[j]]==flat[i]:psi=flat[j]
            else:continue
            left=sum(parity[:i]);between=sum(parity[i+1:j])
            front=(-1)**(parity[i]*left+parity[j]*(left+between)+between)
            for a in range(len(Ts)):
                for x,y,sg in (('+','-',1),('-','+',-1)):
                    mats=[]
                    for t,tr in enumerate(word):
                        out=[]
                        for u,c in enumerate(tr):
                            if (t,u)==loc[i]:out.append(comm[x][a])
                            elif (t,u)==loc[j]:out.append(comm[y][a])
                            else:out.append(fields[c])
                        mats.append(out)
                    # The published completeness relation is minus the real
                    # antisymmetric-basis tensor; this is the original metric.
                    add(result,multitrace(mats),-SIGNS[psi]*sg*front)
        expected={}
        for c,w in row['output']:add(expected,eval_word(tuple(w)),Fraction(c))
        assert result==expected,(seed,word,result,expected)
        checked+=1;nonzero+=bool(result)
        if result:maxcoefficient=max(maxcoefficient,max(abs(c) for c in result.values()))
    return dict(seed=seed,complete_words=checked,nonzero_evaluations=nonzero,
                largest_output_integer=maxcoefficient)

def main():
    t0=time.time();Ts=generators()
    # All 11^4 entries of the completeness tensor, no Monte Carlo.
    all_entries=0
    for a,b,c,d in product(range(N),repeat=4):
        value=-sum(int(T[a,b])*int(T[c,d]) for T in Ts)
        expected=int(a==d and b==c)-int(a==c and b==d)
        assert value==expected;all_entries+=1
    # Every basis vector in the 55-dimensional adjoint representation.
    for X in Ts:
        C=sum((-(T@(T@X-X@T)-(T@X-X@T)@T) for T in Ts),start=np.zeros((N,N),dtype=np.int64))
        assert np.array_equal(C,2*(N-2)*X)
    ordered=[]
    for k,psi in enumerate('abc'):
        other=tuple(i for i in range(3) if i!=k)
        for a,b in ((other,(k,)),((k,),other)):
            value=pair_sign(a,b);assert value==SIGNS[psi]
            ordered.append({'input_flavours':[a,b],'ordered_dotted_coefficient':value})
    rows=json.loads(Path(__file__).with_name('upstream_q1_samples.json').read_text())
    controls=[matrix_audit(rows,seed,Ts) for seed in (20261203,20261204)]
    result={'status':'PASS','independent_matrix_engine':True,'matrix_size':N,
            'generator_count':len(Ts),'complete_tensor_entries_checked':all_entries,
            'adjoint_casimir_basis_checks':len(Ts),'adjoint_casimir':2*(N-2),
            'ordered_active_pairs':ordered,'trace_aA_to_minus_plus':-4*(N-2),
            'exact_integer_controls':controls,
            'integer_arithmetic':'All variable-length multitrace products check int64 bounds before execution; generator and commutator entries have direct bounds 1 and 2; scalar accumulation uses Python integers.',
            'seconds':round(time.time()-t0,3)}
    Path(__file__).with_name('independent_q1_matrix_result.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result),flush=True)

if __name__=='__main__':main()
