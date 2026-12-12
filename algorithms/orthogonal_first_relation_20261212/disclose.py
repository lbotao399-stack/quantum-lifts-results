"""The first stage draws a dimension once, with no ability to reject the draw."""
import json, os, sys
from pathlib import Path
out=Path(sys.argv[1])
draw=os.urandom(16)
N=2*(14+draw[0]%16)
task=dict(group='SO',defining_dimension=N,draw=draw.hex(),
          dotted=[0,0],flavour_total=N+1,length=N,reflection='both',
          charges='All ordered nonnegative triples of this total, no cap per flavour.')
with (out/'TASK.json').open('x') as f:
    f.write(json.dumps(task,indent=2)+'\n')
print(json.dumps(task))
