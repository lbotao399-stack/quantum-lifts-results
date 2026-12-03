"""Independent exact rational check of the freshly regenerated SO(12) full tails."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
import json
ROOT=Path(__file__).resolve().parent
def load(name):return json.loads((ROOT/name).read_text().splitlines()[-1])
def vector(data,scale):return {k:F(int(v),int(data[scale])) for k,v in data['gamma'] if int(v)}
def factor_counts(data):return dict(sorted(Counter(k.count('.')+1 for k,v in data['gamma'] if int(v)).items()))
source=load('first_native.log');alternate=load('first_native_alternate.log')
tail14=load('tail14.log');tail146=load('tail146.log')
a={k:v/8 for k,v in vector(source,'projectorScale').items()}
b=vector(tail14,'scale');c=vector(tail146,'scale')
keys=sorted(a.keys()|b.keys()|c.keys())
residual={k:a.get(k,0)-374400*b.get(k,0)+187200*c.get(k,0) for k in keys}
assert not any(residual.values())
minor=None
for i,j in combinations(keys,2):
    det=b.get(i,0)*c.get(j,0)-b.get(j,0)*c.get(i,0)
    if det:
        minor={'coordinates':[i,j],'determinant':str(det)};break
assert minor is not None
assert vector(source,'projectorScale')==vector(alternate,'projectorScale')
coefficient=F(int(source['zeta']),int(source['nativeCombinedScale']))
assert coefficient==F(int(alternate['zeta']),int(alternate['nativeCombinedScale']))==-33177600
assert factor_counts(source)=={5:5,6:30,7:54}
assert factor_counts(tail14)==factor_counts(tail146)=={5:5,6:30,7:54,8:32}
result={'status':'PASS','arithmetic':'fractions.Fraction','independent_of_upstream_solver':True,
        'source_factors':factor_counts(source),'tail_factors':factor_counts(tail14),
        'complete_union_coordinates':len(keys),'nonzero_residuals':0,
        'tail_rank':2,'nonzero_minor':minor,
        'source_equals':'374400 * Tail14 - 187200 * Tail146',
        'native_third_coefficient':str(coefficient),'alternate_homotopy_agrees':True,
        'scope':'Native source/correction arithmetic only; historical earlier-page quotient completeness is not freshly regenerated here.'}
(ROOT/'independent_tail_check.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result),flush=True)
