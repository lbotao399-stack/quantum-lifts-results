"""Build every terminal homotopy column at the requested pure target weight."""
from collections import Counter
from itertools import chain
from pathlib import Path
import argparse
import json
import sys
import time


def run(drivers, power, colours, out):
    started=time.monotonic()
    sys.path.insert(0,str(Path(drivers).resolve()))
    import mixed_incoming as traces
    from fortuity.full.wordenum import multitraces_with_content
    from orthogonal_glueball_first_pair import GHOSTS
    from orthogonal_glueball_second_pair import tree_split
    from rank_four_lowered_replay import Q1d_multi
    cyclic=multitraces_with_content(tuple(sorted(GHOSTS*power)))
    basis=sorted({w for sign,w in map(traces.so_canon,cyclic) if sign})
    target_sign,target=traces.so_canon((GHOSTS,)*power)
    assert target_sign==1
    primitive_support=set()
    sections=[]
    columns=[]
    for word in basis:
        cochain,section=tree_split(word)
        expected=Counter({word:1});expected.subtract(section)
        assert traces.q(cochain)=={w:n for w,n in expected.items() if n}
        primitive_support.update(cochain)
        if section:
            assert section=={target:1} and word==target
            sections.append(word)
        columns.append({'word':word,'section':[[w,str(c)] for w,c in section.items()],
                        'h':[[w,str(c)] for w,c in sorted(cochain.items())]})
    assert sections==[target]
    for word in primitive_support:
        letters=list(chain.from_iterable(word))
        assert len(letters)==2*power-1 and all(not theta for _,_,theta in letters)
        assert sum(a for a,_,_ in letters)==sum(b for _,b,_ in letters)==power
        assert not Q1d_multi(word,colours,'SO_odd')
    result={'colours':colours,'power':power,'cyclic_words':len(cyclic),
            'orthogonal_words':len(basis),'primitive_words':len(primitive_support),
            'surviving_sections':len(sections),'columns':columns,
            'complete':True,'wall_seconds':time.monotonic()-started,
            'scope':'Every pure-target ordered trace and every terminal homotopy column, not a selected support.'}
    Path(out).write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--drivers',type=Path,required=True)
    parser.add_argument('--power',type=int,required=True)
    parser.add_argument('--colours',type=int,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    result=run(args.drivers,args.power,args.colours,args.out)
    print({k:result[k] for k in ('cyclic_words','orthogonal_words','primitive_words','surviving_sections')})
