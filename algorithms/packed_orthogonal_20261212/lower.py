"""Load only the exact word and adjoint rules of the pinned implementation.

The full production search also loads the numerical frame-construction stack.
No colour frames are needed for the orthogonal proof. The adapters here expose
only the canonical, tree and terminal operations used by the native adjoints.
"""
import sys, types
from functools import lru_cache
from collections import Counter
from itertools import product, permutations
from pathlib import Path

def attach(src):
    base = Path(src).resolve()
    work = base.parent/'su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work'
    sys.path[:0] = [str(base),str(base.parent/'native_solver_20261204'),str(base.parent/'orthogonal_extremal_first_20261203'),str(work/'so8-bmn/vendor'),str(work/'so8-protected')]
    from fortuity.full.words import Q_multi,canon_multi,canon_word
    from fortuity.full.letters import is_ferm
    from q1d_exact import Q1d_multi as reference
    import ctypes as c
    lib=c.CDLL(str(Path(__file__).with_name('libaction.so')))
    fn=lib.qone
    units=[(0,0,(i,)) for i in range(3)]+[(1,0,()),(0,1,())]
    psi=[(0,0,tuple(j for j in range(3) if j!=f)) for f in range(3)]
    ids={t:i for i,t in enumerate(units+psi)}
    buf=c.create_string_buffer(32*256);coeff=(c.c_longlong*256)()
    direct_checks=set()
    @lru_cache(2048)
    def trace(b):return tuple(units[x] for x in b)
    def Q1d_multi(multi,N,group):
        assert N==11 and group=='SO_odd' and sum(len(t) for t in multi)<=14
        if any(v not in ids for t in multi for v in t):
            assert sum(a+b+len(s)-1 for t in multi for a,b,s in t)==1
            return {}
        assert sum(v in psi for t in multi for v in t)==1
        block=bytes(x for t in multi for x in (len(t),*(ids[k] for k in t)))
        n=fn(bytes([len(block)])+block,buf,coeff)
        ans=Counter()
        for i in range(n):
            pos=32*i;stop=pos+1+buf[pos][0];pos+=1
            parts=[]
            while pos<stop:
                k=buf[pos][0];parts.append(trace(buf[pos+1:pos+k+1]));pos+=k+1
            s,u=so_canon(tuple(parts))
            assert s
            ans[u]+=s*coeff[i]
        ans={k:v for k,v in ans.items() if v}
        side=(sum(map(len,multi)),sum(k in psi for k in multi[0]),len(multi))
        if side not in direct_checks:
            independent=Counter()
            for t,a in reference(multi,N,group).items():
                s,u=so_canon(t)
                if s:independent[u]+=s*a
            assert ans=={k:v for k,v in independent.items() if v}
            direct_checks.add(side)
        return ans
    global clear_traces
    def clear_traces():
        canon.cache_clear()
        trace.cache_clear()
    from so11_algebra import commuting_norm
    @lru_cache(4096)
    def canon(t):
        a,u=canon_word(t)
        if not a:return 0,None
        b,v=canon_word(t[::-1])
        f=sum(map(is_ferm,t))
        b*=(-1)**(len(t)+f*(f-1)//2)
        if u==v and a!=b:return 0,None
        return (a,u) if u<=v else (b,v)
    def so_canon(m):
        out=[]
        c=1
        for t in m:
            s,v=canon(tuple(t))
            if not s:return 0,None
            c*=s;out.append(v)
        sign,key=canon_multi(out)
        return c*sign,key
    def q(w):
        res=Counter()
        for mon,a in w.items():
            for raw,b in Q_multi(mon).items():
                c,m=so_canon(raw)
                if c:res[m]+=a*b*c
        return {k:v for k,v in res.items() if v}
    def terminal(w):
        sign=1; parts=[]
        for t in w:
            if len(t)%2:return 0,()
            bos=[0]*3; odd=[]
            for a,b,u in t:
                assert a+b+len(u)==1
                if u:bos[u[0]]+=1
                else:odd.append(b)
            if len(odd)!=len(set(odd)):return 0,()
            if odd==[1,0]:sign*=-1
            parts.append((odd.count(0),odd.count(1),*bos))
        c,m=commuting_norm(tuple(parts))
        return sign*c,m
    for module,functions in [('mixed_incoming',[so_canon,q]),('rank_four_lowered_replay',[terminal,Q1d_multi])]:
        assert module not in sys.modules
        obj=types.ModuleType(module)
        for f in functions:setattr(obj,f.__name__,f)
        sys.modules[module]=obj
    # Import the catalogue, determinant recipes and inverse edge traversal. The flint
    # ranks and dense quotient drivers are unused. The authenticated file on disk is unchanged.
    import ast
    for mod in ['orthogonal_glueball_second_sources','orthogonal_glueball_adjoint_replay']:
        path=base/(mod+'.py')
        tree=ast.parse(path.read_text())
        tree.body=[v for v in tree.body if not isinstance(v,ast.ImportFrom) or v.module not in ('flint','orthogonal_glueball_relation_span')]
        obj=types.ModuleType(mod);sys.modules[mod]=obj
        exec(compile(tree,str(path),'exec'),obj.__dict__)

def make_dual():
    from orthogonal_glueball_second_pair import tree_split
    from orthogonal_glueball_first_pair import PfaffianCoefficient
    from orthogonal_glueball_second_sources import specs
    from orthogonal_glueball_adjoint_replay import parents
    from orthogonal_glueball_third_pair import decode
    from orthogonal_glueball_second_pair import predecessors,S,first_score,tree_columns
    from fractions import Fraction as F
    import mixed_incoming as m
    from rank_four_lowered_replay import terminal,Q1d_multi
    from hashlib import sha256

    pure=(S,)*6
    first={w:F(first_score(11,w)) for w in predecessors([pure]) if first_score(11,w)}
    from orthogonal_glueball_third_pair import encode
    candidates=predecessors(first)
    second={}
    for w in sorted(candidates):
        h,section=tree_split(w)
        expected=Counter({w:1});expected.subtract(section)
        assert m.q(h)=={v:k for v,k in expected.items() if k}
        ans=0
        for word,c in h.items():
            if not any(len(t[2])==2 for tr in word for t in tr):continue
            for key,b in Q1d_multi(word,11,'SO_odd').items():ans-=c*b*first.get(key,0)
        if ans:second[w]=ans
    data=dict(first=[[encode(w),str(x)] for w,x in sorted(first.items())],
              scores=[[encode(w),str(x)] for w,x in sorted(second.items())],tested_words=len(candidates))
    # Independent complete inverse edge enumeration, including empty loops.
    target=terminal(pure)
    audits=[]
    for order,h,g in [(1,first,{pure:1}),(2,second,first)]:
        inputs=tree_columns(h)|set(parents(g,active_even=False))
        digest=sha256()
        for w in sorted(inputs):
            tree=sum(x*h.get(y,0) for y,x in m.q({w:1}).items())
            one=0
            for t,v in Q1d_multi(w,11,'SO_odd').items():
                if order==1:
                    s,u=terminal(t)
                    if u==target[1]:one+=target[0]*s*v
                else:
                    one-=v*first.get(t,0)
            assert tree==one
            digest.update(repr((w,str(tree))).encode())
        audits.append([len(inputs),digest.hexdigest()])
    data['edge_checks']=audits
    from orthogonal_glueball_adjoint_replay import reconnect
    reconnect.cache_clear()
    clear_traces()
    return data
