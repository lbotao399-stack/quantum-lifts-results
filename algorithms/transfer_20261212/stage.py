"""One frozen dispatcher. Nothing at module scope evaluates a physical sector."""
from pathlib import Path
import json,sys,os

def task(slot,draw):
    if slot not in (0,1,2) or len(bytes.fromhex(draw))!=16:raise ValueError
    k=bytes.fromhex(draw)[0]
    if slot<2:
        n=50+32*slot+2*(k%16)
        return dict(slot=slot,draw=draw,group='SO',defining_dimension=n,flavour_total=n+3,
                    dotted=[0,0],Y=n+2,window='all ordered nonnegative flavour triples, both parities',
                    selection='first simultaneous multiplicity, inverse column in slot order')
    r=5+(k&1)
    return dict(slot=slot,draw=draw,group='Sp',rank=r,flavour_first=[2*r-1,2,2,1,1],
                Y=2*r+3,window='full primitive quotient test and all allowed perturbative pages')

def write(path,value):
    with path.open('x') as f:json.dump(value,f,sort_keys=True,indent=1);f.write('\n')

def dispatch(cmd,out,inputs):
    if cmd=='draw':
        v=task(int(inputs[0]),os.urandom(16).hex())
        write(out/'TASK.json',v)
        print(v,flush=True)
        return
    if cmd=='control':
        import sp,validation,symbolic_target
        p=sp.run(4)
        print(sp.review(4,json.loads(json.dumps(p))),flush=True)
        write(out/'Sp4.json',p)
        return
    a=json.loads(Path(inputs[0]).read_text())
    slot=a['slot']
    assert a==task(slot,a['draw'])
    if cmd=='generate':
        if slot<2:
            import so
            result=so.run(a['defining_dimension'],slot)
        else:
            import sp
            result=sp.run(a['rank'])
        write(out/'certificate.json',result)
        print('certificate',result['group'],result['flavour_first'],result['Y'],flush=True)
    elif cmd=='review':
        cert=json.loads(Path(inputs[1]).read_text())
        if slot<2:
            import so_review
            result=so_review.review(a['defining_dimension'],slot,cert)
        else:
            import sp
            result=sp.review(a['rank'],cert)
        assert result['passed']
        write(out/'review.json',result)
        print(result,flush=True)
    else:raise ValueError(cmd)
if __name__=='__main__':
    dispatch(sys.argv[1],Path(sys.argv[2]),sys.argv[3:])
