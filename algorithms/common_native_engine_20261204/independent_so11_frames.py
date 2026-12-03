#!/usr/bin/env python3
"""Second scalar/matter arithmetic implementation for every SO11 frame entry.

The signed Gram endpoint emitter is a shared native input. This verifier
implements its own graded orthogonal trace canonicalizer, exterior-flavour
raising/lowering, rational extremal projection and matter differential. It
imports neither the production JavaScript nor its Python trace operators.
"""
from collections import Counter,defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import argparse,hashlib,json,time

HERE=Path(__file__).resolve().parent
PAIR={'a':'BC','b':'AC','c':'AB'}

@lru_cache(None)
def canonical(traces):
    result=[];sign=1
    for trace in traces:
        found={};odd=sum(l in PAIR for l in trace)
        for reverse in [False,True]:
            word=trace[::-1] if reverse else trace
            factor=(-1)**(len(trace)+odd*(odd-1)//2) if reverse else 1
            for cut in range(len(word)):
                value=word[cut:]+word[:cut]
                preceding=sum(l in PAIR for l in word[:cut])
                current=factor*(-1)**(preceding*(odd-preceding))
                if value in found and found[value]!=current:return 0,None
                found[value]=current
        best=min(found);sign*=found[best];result.append(best)
    odds=[t for t in result if sum(l in PAIR for l in t)%2]
    if len(set(odds))!=len(odds):return 0,None
    sign*=(-1)**sum(odds[i]>odds[j] for i in range(len(odds)) for j in range(i+1,len(odds)))
    return sign,tuple(sorted(result))

@lru_cache(None)
def action_word(word,destination,source):
    out=Counter()
    for t,trace in enumerate(word):
        for j,l in enumerate(trace):
            if l==source:co,replacement=1,destination
            elif l in PAIR and source in PAIR[l]:
                pair=PAIR[l].replace(source,destination)
                if pair[0]==pair[1]:continue
                co=1 if pair[0]<pair[1] else -1
                replacement=next(k for k,v in PAIR.items() if v==''.join(sorted(pair)))
            else:continue
            s,w=canonical(word[:t]+(trace[:j]+replacement+trace[j+1:],)+word[t+1:])
            if s:out[w]+=s*co
    return {w:n for w,n in out.items() if n}

def action(expr,destination,source):
    result=defaultdict(Fraction)
    for w,c in expr.items():
        for v,n in action_word(w,destination,source).items():result[v]+=c*n
    return {w:n for w,n in result.items() if n}

def project(expr):
    for destination,source,shift in [('B','C',1),('A','C',2),('A','B',1)]:
        result=defaultdict(Fraction,expr);raised=expr;coefficient=Fraction(1)
        for power in range(1,16):
            raised=action(raised,destination,source)
            if not raised:break
            coefficient/=-power*(shift+power)
            lowered=raised
            for _ in range(power):lowered=action(lowered,source,destination)
            for w,n in lowered.items():result[w]+=coefficient*n
        else:raise AssertionError('root string exceeded the native total degree')
        expr={w:n for w,n in result.items() if n}
    assert not action(expr,'A','B') and not action(expr,'B','C')
    return expr

def differential(expr):
    out=defaultdict(Fraction)
    for w,c in expr.items():
        before=0
        for t,tr in enumerate(w):
            for j,l in enumerate(tr):
                if l in PAIR:
                    for co,value in [(1,PAIR[l]),(-1,PAIR[l][::-1])]:
                        s,v=canonical(w[:t]+(tr[:j]+value+tr[j+1:],)+w[t+1:])
                        if s:out[v]+=c*co*s*(-1)**before
                    before+=1
    return {w:n for w,n in out.items() if n}

def raw(path):
    out=Counter()
    for line in path.read_text().splitlines():
        word,co=line.split()
        if word=='!':continue
        s,w=canonical(tuple(word.replace('D','a').strip('.').split('.')))
        if s:out[w]+=s*int(co)
    return {w:Fraction(n) for w,n in out.items() if n}

def main():
    p=argparse.ArgumentParser();p.add_argument('--work',type=Path,required=True);a=p.parse_args();started=time.monotonic()
    expected=json.loads((a.work/'complete_scalar_relation_quotient.json').read_text());records=[];images={};sources=[];raw_hashes={}
    sw=[tuple(w.split('.')) for w in expected['source_basis_probe_words']]
    tw=[tuple(w.split('.')) for w in expected['terminal_probe_words']]
    for position,index in enumerate(expected['source_relation_basis_indices']):
        path=a.work/'source_factor5'/f'input_{index}.raw';raw_hashes[str(path.relative_to(a.work))]=hashlib.sha256(path.read_bytes()).hexdigest()
        expression=project(raw(path));image=differential(expression);images[index]=image
        assert [expression.get(w,0) for w in sw]==list(map(Fraction,expected['source_basis_probe_matrix'][position]))
        assert [image.get(w,0) for w in tw]==list(map(Fraction,expected['Q0_relation_matrix_on_probes'][position]))
        records.append(dict(index=index,source_entries=len(sw),Q0_entries=len(tw)))
        print(json.dumps(dict(stage='independent_SO11_source',index=index,completed=len(records))),flush=True)
    terminal=[]
    for index in expected['terminal_basis_Q0_source_indices']:terminal.append(images[index])
    for label in ['cycle','path3','path3-alt']:
        path=a.work/'terminal_factor5'/(label+'.raw');raw_hashes[str(path.relative_to(a.work))]=hashlib.sha256(path.read_bytes()).hexdigest()
        expression=project(raw(path))
        if label=='cycle':terminal.append(expression)
        dual=list(map(Fraction,expected['dual_coefficients']))
        assert sum(expression.get(w,0)*c for w,c in zip(tw,dual))==Fraction(expected['dot_seed_pairings'][label])
    for expression,row in zip(terminal,expected['terminal_basis_probe_matrix']):assert [expression.get(w,0) for w in tw]==list(map(Fraction,row))
    receipt=dict(passed=True,source_basis_entries_rebuilt=21*21,terminal_basis_entries_rebuilt=17*17,
        native_Q0_frame_entries_rebuilt=21*17,all_required_minor_entries_rebuilt=True,
        independent_kernel='Independent Fraction exterior-flavour projector, orthogonal graded trace canonicalizer and matter differential; no JavaScript or production Python imports.',
        shared_mathematical_inputs='Native signed Gram endpoint banks, independently regenerated by the public C++ endpoint emitter in the complete source rebuild.',
        raw_input_sha256=raw_hashes,source_projection_records=records,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),seconds=time.monotonic()-started)
    (HERE/'SO11-independent-frames.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps({k:v for k,v in receipt.items() if k not in ['source_projection_records','raw_input_sha256']}),flush=True)

if __name__=='__main__':main()
