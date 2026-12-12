"""Generate the SO(11) three-page chain with no source or finite-relation table input."""
from pathlib import Path
import argparse,hashlib,json,time,sys
from fractions import Fraction as F
from collections import Counter
from itertools import product
import lower,small,source,relations,independent

def terminal():
    from mixed_incoming import so_canon,q
    from orthogonal_glueball_first_pair import GHOSTS,orientations
    from orthogonal_glueball_second_pair import tree_split
    from rank_four_lowered_replay import Q1d_multi
    gen=[]
    for i,j in product(range(7),repeat=2):
        if i+j>=2:
            for w in orientations((GHOSTS[0],)*i+(GHOSTS[1],)*j):
                gen.append((i,j,w))
    gen.sort(key=lambda item:item[2])
    def visit(a,b,lo=0):
        if a==b==0:
            yield ();return
        for i in range(lo,len(gen)):
            x,y,t=gen[i]
            if x<=a and y<=b:
                for tail in visit(a-x,b-y,i+(x+y)%2):yield (t,)+tail
    c,target=so_canon((GHOSTS,)*6);assert c==1
    out=[];seen=set();sections=0
    def enc(m):
        return [[list(x[:2]) for x in t] for t in m]
    for w in visit(6,6):
        h,s=tree_split(w)
        expected=Counter({w:1});expected.subtract(s)
        assert q(h)=={u:v for u,v in expected.items() if v}
        if s:
            assert s=={target:1} and w==target
            sections+=1
        out.append([enc(w),int(bool(s)),[[enc(x),str(v)] for x,v in h.items()]])
        seen.update(h)
    assert sections==1 and all(not Q1d_multi(m,11,'SO_odd') for m in seen)
    return dict(columns=out,primitive_count=len(seen),sections=sections)

def write(path,data):
    path.write_text(json.dumps(data,sort_keys=True,separators=(',',':'),default=str)+'\n')

def load_oracle(path):
    from so11_oracle import NativeChain
    t=json.loads(path.read_text())
    return NativeChain(t,t)

def trim():
    import ctypes,gc
    gc.collect()
    ctypes.CDLL(None).malloc_trim(0)

def main(src,dest):
    assert __debug__
    dest.mkdir(exist_ok=True,parents=True)
    assert not any(dest.iterdir())
    stages=[]
    def stage(label,fn,*args):
        start=time.monotonic_ns(); cpu=time.process_time_ns()
        result=fn(*args)
        stages.append(dict(name=label,wall_ns=time.monotonic_ns()-start,cpu_ns=time.process_time_ns()-cpu))
        return result
    stage('initialize word and path conventions',lower.attach,src)
    from orthogonal_glueball_first_pair import PfaffianCoefficient
    from singlet_chain_projection import spectral_inventory
    proj=stage('generate scalar determinant',PfaffianCoefficient,3,0)
    recipe=dict(type='tensor_natural_Pfaffian_primitive',degree=15,scalar_determinant_degree=3,
                odd_markers=list(range(6)),double_ghost_tiles=0,marker_differential=sorted(proj.weights.items()),
                coefficient_oracle='solve.load_oracle(packet).coefficient(stage,word)',
                trace_log='1/2 Tr log(1+A)',primitive='natural reversal, then full tree splits')
    dual=stage('build adjoints and verify complete inverse incidences',lower.make_dual)
    trim()
    basis,sel,k,n=stage('joint invariant kernel',small.kernel)
    specs,rows,scores=stage('all finite relations and scores',relations.calculate,basis,dual)
    relations.convert.cache_clear()
    relations.orbit.cache_clear()
    trim()
    ofile=dest/'orbits.txt'
    restricted,raw,counts,mult=stage('reconstruct source and one-loop images',source.run,basis,sel,dual,ofile)
    trim()
    first=[sum((v*restricted[j] for j,v in r.items()),F()) for r in k]
    chosen,weights,columns,values,delta=stage('solve first continuation and descend second adjoint',
                                          small.solve,rows,scores,first)
    assert raw+delta!=0
    t=dict(N=11,level=36,source_definition=recipe,dual=dual,terminal=stage('all terminal words',terminal),
           projectors=stage('full singlet inventory',spectral_inventory),
           rows=[dict(spec=s,ordered=x,second_score=y) for s,x,y in zip(specs,rows,scores)],
           frame=dict(columns=sel,rank=len(basis)-len(sel),equations=n,counts=counts,multiple=mult,kernel=k),
           ordered_basis=basis,first_trace=first,
           first_correction=dict(correction_coefficients=dict(zip(chosen,weights))),
           descent=dict(columns=columns,weights=values),raw_third=raw,finite_third=delta,
           third_coordinate=raw+delta,
           chain=['natural(Pfaffian relation)','tree(finite correction - Q1 O0)','-tree(Q1 O1)','-tree(Q1 O2)'])
    certificate=dest/'certificate.json'
    stage('write executable chain',write,certificate,t)
    third=t['third_coordinate']
    del t,rows,scores,dual,k,basis
    trim()
    stage('instantiate native oracle',load_oracle,certificate)
    trim()
    review=stage('independent theorem and contraction verification',independent.audit,certificate,ofile)
    result=dict(passed=review['passed'],third_differential=str(third),review=review,
                hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (certificate,ofile)},stages=stages)
    write(dest/'result.json',result)
    print(json.dumps(result),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--sources',required=True,type=Path)
    ap.add_argument('--out',required=True,type=Path)
    arg=ap.parse_args()
    main(arg.sources,arg.out)
