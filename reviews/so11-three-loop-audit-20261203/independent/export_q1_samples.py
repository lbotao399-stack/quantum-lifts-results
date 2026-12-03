"""Serialize public upstream controls; the independent checker imports none of these modules."""
from pathlib import Path
import sys,json,hashlib,argparse
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--source-directory',type=Path,required=True,
                    help='Pinned public directory containing align_pair.py and terminal_primitive.py')
SOURCE=parser.parse_args().source_directory.resolve()
sys.path.insert(0,str(SOURCE))
import align_pair as a
from terminal_primitive import LETTERS,Q1d_multi,traces
letters=a.check_ordered_pairs();names={v:k for k,v in letters.items()}
rows=[]
for words in a.probes():
    original=tuple(tuple(letters[c] for c in tr) for tr in words)
    s,can=traces.so_canon(original)
    output={}
    if s:
        for w,c in Q1d_multi(can,11,'SO_odd').items():
            sg,t=traces.so_canon(w)
            if sg:output[t]=output.get(t,0)+s*sg*c
    encoded=[[str(c),[''.join(names[l] for l in tr) for tr in w]] for w,c in sorted(output.items()) if c]
    rows.append({'input':words,'output':encoded})
path=Path(__file__).with_name('upstream_q1_samples.json')
path.write_text(json.dumps(rows,separators=(',',':'))+'\n')
print(len(rows),'source controls exported',hashlib.sha256(path.read_bytes()).hexdigest())
